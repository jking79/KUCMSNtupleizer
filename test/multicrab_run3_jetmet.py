#!/usr/bin/env python3
"""
CRAB submission script - KUCMSNtupleizer
Run3 MiniAOD multi-year: JetMET (2022) / JetMET0+JetMET1 (2023-2025)
Event filter: SVHPMet100, SV processing: ON

Usage examples:
  All 2023 eras, both streams (file-based, default):
    python multicrab_run3_jetmet.py --year 2023

  2024 JetMET0 only, eras C through F:
    python multicrab_run3_jetmet.py --year 2024 --streams JetMET0 --eras C-F

  2022 specific eras:
    python multicrab_run3_jetmet.py --year 2022 --eras E,F,G

  Mixed era list with a range:
    python multicrab_run3_jetmet.py --year 2024 --eras A,C-E,G

  FileBased, one file per job, is the default (2024: 43,621 jobs, at most 7,474 per
  task, below CRAB's 10,000-job cap). Automatic splitting sizes jobs to
  --target-runtime minutes; at ~1.2 s/event an 8 h target gives >10,000 jobs for
  the largest 2024 eras, so check the job count before using it:
    python multicrab_run3_jetmet.py --year 2023 --splitting Automatic --target-runtime 1200

  Lumi-based splitting (50 lumisections per job):
    python multicrab_run3_jetmet.py --year 2023 --splitting LumiBased --lumis-per-job 50

  Dry run (print full config, do not submit):
    python multicrab_run3_jetmet.py --year 2024 --eras A,B --dry-run

  Build the sandbox exactly as CRAB would and report its size/content (no submission):
    python multicrab_run3_jetmet.py --year 2024 --check-sandbox

Sandbox slimming:
  CRAB tars lib/, python/, cfipython/ and every src/**/{data,interface,python}
  directory of $CMSSW_BASE, so unrelated packages in the same release area
  (e.g. HiggsAnalysis/CombinedLimit, whose data/ alone is ~300 MB) push the
  sandbox past CRAB's 120 MB limit. This script restricts the sandbox to the
  packages in --sandbox-packages (default: KUCMSNtupleizer), so nothing has to
  be deleted from the release area before submitting.
"""

import os
import sys
import shutil
import argparse
from CRABAPI.RawCommand import crabCommand
from CRABClient.ClientExceptions import ClientException

# Path to the CMSSW pset, resolved relative to this script's location
PSET_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'llpgana_miniaod.py')
CERT_DIR  = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'certifications')

# Fixed parameters (edit only when these genuinely change)
NTUPLE_VERSION = 'v35'
EVENT_FILTER   = 'eventFilter=SVHPMet100'
STORAGE_SITE   = 'T3_US_FNALLPC'
STORAGE_BASE   = '/store/group/lpcsusylep/jaking/KUCMSNtuple'
SITE_BLACKLIST = ['T2_CH_CSCS', 'T2_ES_CIEMAT']

NO_LUMI_MASK = 'None'

# CRAB limits (CRABClient Commands/submit.py, ServerUtilities.FILE_SIZE_LIMIT)
AUTOMATIC_RUNTIME_MIN = 180    # minutes
AUTOMATIC_RUNTIME_MAX = 2700   # minutes
SANDBOX_LIMIT_MB      = 120

# Files that never belong in the sandbox, even inside a kept package
SANDBOX_JUNK_SUFFIXES = ('.root', '.sqlite', '.pdf', '.png', '.pyc', '.log',
                         '.tgz', '.tar.gz', '~')

# -----------------------------------------------------------------------
# Per-year configuration
#
# global_tag : VERIFY before running a new year/campaign.
#              The tag must match the CMSSW release used for that dataset.
# lumi_json  : Golden JSON for that year (must exist under certifications/);
#              only applied with --lumi-mask golden (default: no lumi mask).
# run_era    : pset runera parameter (all Run3 data uses 'Run3').
# streams    : primary datasets available for that year.
#              2022 uses a single 'JetMET' stream; later years split into
#              JetMET0 and JetMET1.
# -----------------------------------------------------------------------
YEAR_CONFIG = {
    '2022': {
        # Confirmed via DAS dataset configs (Run2022G-19Dec2023-v1).
        # Verify other eras (C-F) in DAS if they differ.
        'global_tag': '140X_dataRun3_v17',
        'lumi_json' : os.path.join(CERT_DIR, 'Cert_Collisions2022_355100_362760_Golden.json'),
        'run_era'   : 'runera=Run3_2022',
        'streams'   : ['JetMET'],
    },
    '2023': {
        # 19Dec2023 reprocessing - same tag as 2022 (unified campaign under CMSSW 14_0_X)
        'global_tag': '150X_dataRun3_v8',
        'lumi_json' : os.path.join(CERT_DIR, 'Cert_Collisions2023_366442_370790_Golden.json'),
        'run_era'   : 'runera=Run3_2023',
        'streams'   : ['JetMET0', 'JetMET1'],
    },
    '2024': {
        # MINIv6NANOv15 re-reco campaign under CMSSW 15_0_X
        'global_tag': '150X_dataRun3_v2',
        'lumi_json' : os.path.join(CERT_DIR, 'Cert_Collisions2024_378981_386951_Golden.json'),
        'run_era'   : 'runera=Run3_2024',
        'streams'   : ['JetMET0', 'JetMET1'],
    },
    '2025': {
        # All 2025 PromptReco eras (B-G) were produced with 150X_dataRun3_Prompt_v1
        # (confirmed via DAS dataset configs through era G).
        # runera=Run3_2025 is required: llpgana_miniaod.py sets isCC=True only when
        # "Run3_2025" is in the runera string (doUnCC correction for 2025 data).
        'global_tag': '150X_dataRun3_Prompt_v1',
        'lumi_json' : os.path.join(CERT_DIR, 'Cert_Collisions2025_391658_398903_Golden.json'),
        'run_era'   : 'runera=Run3_2025',
        'streams'   : ['JetMET0', 'JetMET1'],
    },
}

# -----------------------------------------------------------------------
# Dataset catalog
# Structure: DATASETS[year][stream][era] = DAS path (str) or [path, ...] (list)
#
# Notes:
#   - A list value means multiple datasets exist for the same era (e.g. v1
#     and v2 that must both be processed). build_dataset_list flattens them
#     into separate jobs automatically.
#   - Where only one version is needed, a plain string is used.
#   - 2022 uses a single 'JetMET' stream (no 0/1 split).
#   - 2025 starts at era B (no A exists).
# -----------------------------------------------------------------------
DATASETS = {
    '2022': {
        'JetMET': {
            'C': '/JetMET/Run2022C-19Dec2023-v1/MINIAOD',
            'D': '/JetMET/Run2022D-19Dec2023-v1/MINIAOD',
            'E': '/JetMET/Run2022E-19Dec2023-v1/MINIAOD',
            'F': '/JetMET/Run2022F-19Dec2023-v2/MINIAOD',
            'G': '/JetMET/Run2022G-19Dec2023-v1/MINIAOD',
        },
    },
    '2023': {
        'JetMET0': {
            'B': '/JetMET0/Run2023B-19Dec2023-v1/MINIAOD',
            'C': '/JetMET0/Run2023C-19Dec2023-v1/MINIAOD',
            'D': '/JetMET0/Run2023D-19Dec2023-v1/MINIAOD',
        },
        'JetMET1': {
            'B': '/JetMET1/Run2023B-19Dec2023-v1/MINIAOD',
            'C': '/JetMET1/Run2023C-19Dec2023-v1/MINIAOD',
            'D': '/JetMET1/Run2023D-19Dec2023-v1/MINIAOD',
        },
    },
    '2024': {
        'JetMET0': {
            'C': '/JetMET0/Run2024C-MINIv6NANOv15-v1/MINIAOD',
            'D': '/JetMET0/Run2024D-MINIv6NANOv15-v1/MINIAOD',
            'E': '/JetMET0/Run2024E-MINIv6NANOv15-v1/MINIAOD',
            'F': '/JetMET0/Run2024F-MINIv6NANOv15-v2/MINIAOD',
            'G': '/JetMET0/Run2024G-MINIv6NANOv15-v2/MINIAOD',
            'H': '/JetMET0/Run2024H-MINIv6NANOv15-v2/MINIAOD',
            'I': ['/JetMET0/Run2024I-MINIv6NANOv15-v2/MINIAOD',
                  '/JetMET0/Run2024I-MINIv6NANOv15_v2-v1/MINIAOD'],
        },
        'JetMET1': {
            'C': '/JetMET1/Run2024C-MINIv6NANOv15-v1/MINIAOD',
            'D': '/JetMET1/Run2024D-MINIv6NANOv15-v1/MINIAOD',
            'E': '/JetMET1/Run2024E-MINIv6NANOv15-v1/MINIAOD',
            'F': '/JetMET1/Run2024F-MINIv6NANOv15-v2/MINIAOD',
            'G': '/JetMET1/Run2024G-MINIv6NANOv15-v2/MINIAOD',
            'H': '/JetMET1/Run2024H-MINIv6NANOv15-v2/MINIAOD',
            'I': ['/JetMET1/Run2024I-MINIv6NANOv15-v1/MINIAOD',
                  '/JetMET1/Run2024I-MINIv6NANOv15_v2-v2/MINIAOD'],
        },
    },
    '2025': {
        'JetMET0': {
            # No era A exists for 2025
            'B': '/JetMET0/Run2025B-PromptReco-v1/MINIAOD',
            'C': ['/JetMET0/Run2025C-PromptReco-v1/MINIAOD',
                  '/JetMET0/Run2025C-PromptReco-v2/MINIAOD'],
            'D': '/JetMET0/Run2025D-PromptReco-v1/MINIAOD',
            'E': '/JetMET0/Run2025E-PromptReco-v1/MINIAOD',
            'F': ['/JetMET0/Run2025F-PromptReco-v1/MINIAOD',
                  '/JetMET0/Run2025F-PromptReco-v2/MINIAOD'],
            'G': '/JetMET0/Run2025G-PromptReco-v1/MINIAOD',
        },
        'JetMET1': {
            # No era A exists for 2025
            'B': '/JetMET1/Run2025B-PromptReco-v1/MINIAOD',
            'C': ['/JetMET1/Run2025C-PromptReco-v1/MINIAOD',
                  '/JetMET1/Run2025C-PromptReco-v2/MINIAOD'],
            'D': '/JetMET1/Run2025D-PromptReco-v1/MINIAOD',
            'E': '/JetMET1/Run2025E-PromptReco-v1/MINIAOD',
            'F': ['/JetMET1/Run2025F-PromptReco-v1/MINIAOD',
                  '/JetMET1/Run2025F-PromptReco-v2/MINIAOD'],
            'G': '/JetMET1/Run2025G-PromptReco-v1/MINIAOD',
        },
    },
}


# -----------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------

def parse_era_list(era_str):
    """
    Parse an era selector string into a sorted list of uppercase era letters.

    Supports:
      - Comma-separated single letters : 'B,D,G'   -> ['B', 'D', 'G']
      - Hyphen ranges                  : 'C-F'     -> ['C', 'D', 'E', 'F']
      - Mixed                          : 'A,C-E,G' -> ['A', 'C', 'D', 'E', 'G']

    Returns None if era_str is empty/None, meaning 'all available eras'.
    """
    if not era_str:
        return None
    result = []
    for token in era_str.upper().split(','):
        token = token.strip()
        if len(token) == 3 and token[1] == '-' and token[0].isalpha() and token[2].isalpha():
            result.extend(chr(c) for c in range(ord(token[0]), ord(token[2]) + 1))
        elif len(token) == 1 and token.isalpha():
            result.append(token)
        else:
            sys.exit(f'ERROR: Unrecognised era token "{token}". '
                     'Use single letters (A) or hyphen ranges (C-F).')
    return sorted(set(result))


def parse_stream_list(stream_str, year):
    """Return list of selected streams, validated against the year's available streams."""
    available = YEAR_CONFIG[year]['streams']
    if not stream_str:
        return list(available)
    selected = [s.strip() for s in stream_str.split(',')]
    invalid  = [s for s in selected if s not in available]
    if invalid:
        sys.exit(f'ERROR: Stream(s) {invalid} not available for {year}. '
                 f'Available: {available}')
    return selected


def build_dataset_list(year, streams, eras):
    """
    Collect the DAS paths to submit.

    year    : string year key, e.g. '2024'
    streams : list of stream names, already validated
    eras    : list of era letters, or None for all available eras

    Missing (stream, era) combinations produce a warning and are skipped.
    """
    year_data = DATASETS.get(year, {})
    selected  = []
    for stream in streams:
        stream_data = year_data.get(stream, {})
        era_keys    = eras if eras is not None else sorted(stream_data.keys())
        for era in era_keys:
            if era in stream_data:
                entry = stream_data[era]
                if isinstance(entry, list):
                    selected.extend(entry)
                else:
                    selected.append(entry)
            else:
                print(f'WARNING: {year}/{stream}/Era-{era} not in catalog, skipping.')
    return selected


def make_trial_name(year, output_tag, version):
    short_year = year[2:]  # '2024' -> '24'
    name = f'kucmsntuple_JetMET_R{short_year}_SVHPM100_MiniAOD_{version}'
    if output_tag:
        name += f'_{output_tag}'
    return name


def parse_dataset_path(path):
    """Return (primary, run_era, tier) from a DAS path /Primary/RunEra/Tier."""
    parts = path.strip('/').split('/')
    return parts[0], parts[1], parts[2]


def get_lumi_mask(args, cfg_year):
    """
    Return the lumi mask path, or None. Ntuples are produced WITHOUT a lumi mask
    by default (every lumi of the dataset); the golden JSON is applied downstream.
    'golden' selects the year's golden JSON; any other value is a JSON path
    (e.g. a recovery notFinishedLumis.json).
    """
    mask = args.recovery_lumi_mask
    if not mask or mask == NO_LUMI_MASK:
        return None
    if mask == 'golden':
        return cfg_year['lumi_json']
    return mask


# -----------------------------------------------------------------------
# Sandbox slimming
# -----------------------------------------------------------------------

def make_sandbox_filter(packages, base_filter):
    """
    Return a tarfile filter that keeps only what cmsRun needs from `packages`.

    CRAB adds each directory with tarfile.add(..., filter=excludeFromTar);
    returning None for a directory also skips everything below it. Archive
    names look like '<CMSSW_VERSION>/<top>/...'. Members outside the CMSSW
    tree (PSet.py, PSet.pkl, user inputFiles) are left alone.
    """
    cmssw_version = os.environ.get('CMSSW_VERSION', '')
    packages = tuple(packages)

    def keep(tarinfo):
        parts = tarinfo.name.split('/')
        if parts[0] != cmssw_version or len(parts) < 2:
            return base_filter(tarinfo)

        rel  = parts[1:]
        top  = rel[0]
        name = parts[-1]

        if name == '__pycache__' or name.startswith('#') or name.endswith(SANDBOX_JUNK_SUFFIXES):
            return None

        if top in ('lib', 'biglib', 'module', 'bin'):
            # <top>/<arch>/<file>: flat directory, select by file name.
            # Dot files (.edmplugincache, ...) are SCRAM bookkeeping and kept.
            if len(rel) > 2 and not (name.startswith('.') or any(p in name for p in packages)):
                return None
        elif top == 'python':
            # python/<Pkg>/<SubPkg>/...
            if len(rel) > 2 and rel[1] not in packages:
                return None
            if len(rel) == 2 and tarinfo.isdir() and rel[1] not in packages:
                return None
        elif top == 'cfipython':
            # cfipython/<arch>/<Pkg>/...
            if len(rel) > 2 and rel[2] not in packages:
                return None
        elif top == 'src':
            # src/<Pkg>/<SubPkg>/.../{data,interface,python}
            if len(rel) > 1 and rel[1] not in packages:
                return None
        # config/SCRAM/hooks, external: kept as CRAB packs them
        return base_filter(tarinfo)

    return keep


def install_sandbox_filter(packages):
    """Make CRAB's UserTarball use the slimming filter for every tarball it builds."""
    import CRABClient.JobType.UserTarball as user_tarball
    if not hasattr(user_tarball, 'excludeFromTar'):
        sys.exit('ERROR: CRABClient.JobType.UserTarball.excludeFromTar not found; this CRAB '
                 'client packs the sandbox differently and the slimming filter cannot be '
                 'installed. Rerun with --no-slim-sandbox to submit the full release area.')
    base = getattr(user_tarball, '_kucms_original_excludeFromTar', user_tarball.excludeFromTar)
    user_tarball._kucms_original_excludeFromTar = base
    user_tarball.excludeFromTar = make_sandbox_filter(packages, base)


def check_sandbox(args):
    """
    Build the sandbox with CRAB's own UserTarball (same directories, same filter)
    and report its size and largest members. Nothing is uploaded.
    """
    import logging
    import tempfile
    from CRABClient.UserUtilities import config as CRABConfig
    from CRABClient.JobType.UserTarball import UserTarball

    cfg = CRABConfig()
    cfg.JobType.pluginName = 'Analysis'
    cfg.JobType.psetName   = PSET_PATH

    tmpdir = tempfile.mkdtemp(prefix='sandbox_check_')
    path   = os.path.join(tmpdir, 'sandbox.tgz')
    try:
        tarball = UserTarball(name=path, mode='w:bz2', config=cfg,
                              logger=logging.getLogger('sandbox-check'))
        tarball.addFiles(userFiles=[], cfgOutputName=None)
        tarball.close()
        size_mb = os.path.getsize(path) / 1024**2
        content = sorted(tarball.content, reverse=True)
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)

    names = [n for _, n in content]
    print(f'\nSandbox: {size_mb:.1f} MB compressed (CRAB limit {SANDBOX_LIMIT_MB} MB), '
          f'{len(names)} members, {sum(s for s, _ in content) / 1024**2:.1f} MB uncompressed')
    print('Largest members:')
    for size, name in content[:15]:
        print(f'  {size / 1024**2:8.2f} MB  {name}')

    tops = sorted({n.split('/')[2] for n in names
                   if n.count('/') >= 2 and n.split('/')[1] == 'src'})
    print(f'Packages under src/: {", ".join(tops) or "none"}')

    required = ['pluginKUCMSNtupleizerKUCMSNtupleizerAuto.so',
                'libKUCMSNtupleizerKUCMSNtupleizer.so',
                '.edmplugincache']
    missing = [r for r in required if not any(n.endswith('/' + r) for n in names)]
    if missing:
        print(f'ERROR: sandbox is missing {missing}. Run scram b first?')
        return 1
    if size_mb > SANDBOX_LIMIT_MB:
        print('ERROR: sandbox exceeds the CRAB limit.')
        return 1
    print('OK')
    return 0


# -----------------------------------------------------------------------
# Local test
# -----------------------------------------------------------------------

XROOTD_REDIRECTOR = 'root://cmsxrootd.fnal.gov/'


def das_file_count(dataset_path):
    """Number of files in dataset_path from DAS, or None on failure."""
    import json
    import subprocess
    result = subprocess.run(['dasgoclient', '--query', f'summary dataset={dataset_path}'],
                            capture_output=True, text=True)
    try:
        return int(json.loads(result.stdout)[0]['nfiles'])
    except (ValueError, LookupError, TypeError):
        return None


def check_job_count(datasets, args):
    """
    Exit before submitting if the selection would exceed --max-jobs in total.
    Exact for FileBased splitting without a lumi mask (one job per files_per_job
    files); an upper bound with a lumi mask. Other splittings cannot be counted.
    """
    if args.splitting != 'FileBased':
        print(f'WARNING: job count cannot be predicted for {args.splitting} splitting; '
              f'--max-jobs {args.max_jobs} is NOT enforced.\n')
        return
    print('  Jobs per dataset (DAS file count, FileBased):')
    total = 0
    for ds in datasets:
        nfiles = das_file_count(ds)
        if nfiles is None:
            sys.exit(f'ERROR: could not get the file count of {ds} from DAS (VOMS proxy?). '
                     'Rerun with --max-jobs 0 to skip the job-count check.')
        njobs = -(-nfiles // args.files_per_job)
        total += njobs
        print(f'    {njobs:6d}  {ds}')
    print(f'  Total jobs     : {total}  (limit {args.max_jobs}; jobs already in CRAB not included)\n')
    if total > args.max_jobs:
        sys.exit(f'ERROR: {total} jobs exceed --max-jobs {args.max_jobs}. Submit fewer '
                 'streams/eras at a time (see --streams / --eras).')


def get_test_file_from_das(dataset_path):
    """
    Return one /store/... file path for dataset_path via dasgoclient.
    Requires a valid VOMS proxy. Returns None on failure.
    """
    import subprocess
    result = subprocess.run(
        ['dasgoclient', '--query', f'file dataset={dataset_path}', '--limit', '1'],
        capture_output=True, text=True,
    )
    if result.returncode != 0:
        print(f'dasgoclient error:\n{result.stderr.strip()}')
        return None
    lines = result.stdout.strip().splitlines()
    return lines[0] if lines else None


def local_test(dataset_path, year, args):
    cfg_year = YEAR_CONFIG[year]
    lumi_mask = get_lumi_mask(args, cfg_year)

    # Resolve input file
    input_file = args.input_file
    if not input_file:
        print(f'Querying DAS for a test file from:\n  {dataset_path}')
        input_file = get_test_file_from_das(dataset_path)
        if not input_file:
            print('ERROR: Could not retrieve a file from DAS.')
            print('       Check your VOMS proxy or supply a file with --input-file.')
            sys.exit(1)
        print(f'Found: {input_file}')

    # Prepend xrootd redirector for bare /store/ paths
    if input_file.startswith('/store/'):
        input_file = XROOTD_REDIRECTOR + input_file

    pset_params = [
        f'globalTag={cfg_year["global_tag"]}',
        'multicrab=True',   # required so the pset reads runera from command line
        'hasGenInfo=False',
        'doSV=True',
        EVENT_FILTER,
        cfg_year['run_era'],
        f'inputFiles={input_file}',
        f'maxEvents={args.max_events}',
        'outputFileName=kucmsntuple_localtest.root',
    ]

    cmd_parts = ['cmsRun', PSET_PATH] + pset_params
    # Pretty-print with line continuations for readability
    cmd_display = 'cmsRun ' + PSET_PATH + ' \\\n    ' + ' \\\n    '.join(pset_params)

    print(f'\n{"="*70}')
    print(f'  Local test')
    print(f'  Dataset    : {dataset_path}')
    print(f'  Global tag : {cfg_year["global_tag"]}')
    if lumi_mask is None:
        print(f'  Lumi JSON  : {NO_LUMI_MASK}  (all lumis)')
    else:
        print(f'  Lumi JSON  : {lumi_mask}')
    print(f'  Input file : {input_file}')
    print(f'  Max events : {args.max_events}')
    print(f'  Output     : kucmsntuple_localtest.root')
    print(f'{"="*70}')
    print(f'\ncmsRun command:\n\n  {cmd_display}\n')

    if args.run:
        import subprocess
        sys.exit(subprocess.run(cmd_parts).returncode)


# -----------------------------------------------------------------------
# Submission
# -----------------------------------------------------------------------

def submit_dataset(dataset_path, year, trial, args):
    from CRABClient.UserUtilities import config as CRABConfig

    cfg_year     = YEAR_CONFIG[year]
    lumi_mask    = get_lumi_mask(args, cfg_year)
    primary, run_era, tier = parse_dataset_path(dataset_path)
    request_name = f'{trial}_{primary}_{run_era}_request'
    output_tag   = f'{trial}_{primary}_{tier}_{run_era}'

    if len(request_name) > 100:
        sys.exit(f'ERROR: request name too long ({len(request_name)} chars, max 100):\n  {request_name}')

    print(f'\n{"="*70}')
    print(f'  Dataset    : {dataset_path}')
    print(f'  Request    : {request_name}')
    print(f'  Output dir : {STORAGE_BASE}/{trial}/')
    print(f'{"="*70}')

    project_dir = os.path.join(args.work_area, f'crab_{request_name}')
    if os.path.exists(project_dir):
        print(f'  SKIPPED: {project_dir} already exists (a task with this request name was '
              'submitted before). Use a new --ntuple-version / --output-tag, or --work-area.')
        return False

    if args.dry_run:
        print('  [DRY RUN] Skipping submission.')
        return True

    cfg = CRABConfig()
    cfg.General.workArea    = args.work_area
    cfg.General.requestName = request_name

    cfg.JobType.pluginName  = 'Analysis'
    cfg.JobType.psetName    = PSET_PATH
    cfg.JobType.maxMemoryMB = args.max_memory
    # CRAB rejects maxJobRuntimeMin with Automatic splitting (it sets the limit itself)
    if args.splitting != 'Automatic':
        cfg.JobType.maxJobRuntimeMin = args.max_runtime
    cfg.JobType.pyCfgParams = [
        f'globalTag={cfg_year["global_tag"]}',
        'multicrab=True',
        'hasGenInfo=False',
        'doSV=True',
        EVENT_FILTER,
        cfg_year['run_era'],
    ]

    cfg.section_('Site')
    cfg.Site.blacklist   = SITE_BLACKLIST
    cfg.Site.storageSite = STORAGE_SITE

    cfg.Data.inputDataset     = dataset_path
    if lumi_mask is not None:
        cfg.Data.lumiMask     = lumi_mask
    cfg.Data.splitting        = args.splitting
    cfg.Data.unitsPerJob      = units_per_job(args)
    cfg.Data.publication      = False
    cfg.Data.outLFNDirBase    = f'{STORAGE_BASE}/{trial}/'
    cfg.Data.outputDatasetTag = output_tag

    try:
        crabCommand('submit', config=cfg, dryrun=args.crab_dryrun)
    except ClientException as e:
        print(f'ERROR: Submission failed for {dataset_path}:\n  {e}')
        return False
    # The local copy of the uploaded sandbox is not needed after submission
    shutil.rmtree(os.path.join(project_dir, 'inputs'), ignore_errors=True)
    return True


def units_per_job(args):
    """Data.unitsPerJob for the chosen splitting (minutes of runtime for Automatic)."""
    return {
        'Automatic'          : args.target_runtime,
        'LumiBased'          : args.lumis_per_job,
        'EventAwareLumiBased': args.events_per_job,
        'FileBased'          : args.files_per_job,
    }[args.splitting]


# -----------------------------------------------------------------------
# Main
# -----------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description='Submit Run3 MiniAOD JetMET datasets to CRAB (SVHPMet100, SV ON)',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        '--year',
        required=True,
        choices=sorted(YEAR_CONFIG.keys()),
        help='Data-taking year (sets global tag, lumi JSON, and available streams)',
    )
    parser.add_argument(
        '--streams',
        default='',
        help=('Comma-separated list of streams to include. '
              '2022: JetMET only. 2023+: JetMET0 and/or JetMET1. '
              'Omit to include all streams for the selected year.'),
    )
    parser.add_argument(
        '--eras',
        default='',
        help=('Comma-separated era letters or hyphen ranges '
              '(e.g. "B,D", "C-F", "A,C-E,G"). '
              'Omit to submit all available eras for the selected year.'),
    )
    parser.add_argument(
        '-w', '--work-area',
        default='',
        help=('CRAB work area directory. '
              'Defaults to the trial name: kucmsntuple_JetMET_R<YY>_SVHPM100_MiniAOD_<ver>.'),
    )
    parser.add_argument(
        '--ntuple-version',
        default=NTUPLE_VERSION,
        help='NTuple version used in the trial/output name',
    )
    parser.add_argument(
        '--splitting',
        default='FileBased',
        choices=['FileBased', 'Automatic', 'LumiBased', 'EventAwareLumiBased'],
        help=('CRAB job splitting mode. FileBased with --files-per-job 1 gives one job per '
              'input file. Automatic sizes jobs to --target-runtime from probe jobs.'),
    )
    parser.add_argument(
        '-t', '--target-runtime',
        type=int, default=480,
        help=(f'Target job runtime in minutes (Automatic splitting only, '
              f'{AUTOMATIC_RUNTIME_MIN}-{AUTOMATIC_RUNTIME_MAX})'),
    )
    parser.add_argument(
        '-n', '--files-per-job',
        type=int, default=1,
        help='Files per job (FileBased splitting only)',
    )
    parser.add_argument(
        '-l', '--lumis-per-job',
        type=int, default=50,
        help='Lumisections per job (LumiBased splitting only)',
    )
    parser.add_argument(
        '-e', '--events-per-job',
        type=int, default=40000,
        help='Events per job (EventAwareLumiBased splitting only)',
    )
    parser.add_argument(
        '-o', '--output-tag',
        default='',
        help='Extra label appended to the trial/output name',
    )
    parser.add_argument(
        '--max-memory',
        type=int, default=2500,
        help='Max memory per job in MB (2024 v34 jobs averaged ~2.0 GB)',
    )
    parser.add_argument(
        '--max-runtime',
        type=int, default=1800,
        help='Max job runtime in minutes (not used with Automatic splitting)',
    )
    parser.add_argument(
        '--sandbox-packages',
        default='KUCMSNtupleizer',
        help='Comma-separated src/ packages to ship in the CRAB sandbox; everything else is left out',
    )
    parser.add_argument(
        '--no-slim-sandbox',
        action='store_true',
        help='Ship the whole release area, as CRAB does by default',
    )
    parser.add_argument(
        '--check-sandbox',
        action='store_true',
        help='Build the sandbox locally, report its size and content, and exit',
    )
    parser.add_argument(
        '--dry-run',
        action='store_true',
        help='Print full job config for each dataset but do not submit',
    )
    parser.add_argument(
        '--max-jobs',
        type=int, default=10000,
        help=('Refuse to submit if this selection would create more jobs than this in total '
              '(CRAB per-user cap). Counted from DAS file counts for FileBased splitting. '
              'Jobs you already have in CRAB are NOT counted. 0 disables the check.'),
    )
    parser.add_argument(
        '--crab-dryrun',
        action='store_true',
        help=('Run "crab submit --dryrun": upload the sandbox, test-run a few events on a '
              'CRAB worker and report the job count/runtime estimate, without submitting '
              'jobs. Use a separate --work-area so the real submission is not skipped. '
              'Not available with Automatic splitting.'),
    )
    parser.add_argument(
        '-y', '--yes',
        action='store_true',
        help='Skip the confirmation prompt and submit immediately',
    )

    # --- local test options ---
    parser.add_argument(
        '--local-test',
        action='store_true',
        help=('Build and print a cmsRun command for a quick local test '
              '(one file, limited events). No CRAB submission is done. '
              'Automatically queries DAS for a file unless --input-file is given.'),
    )
    parser.add_argument(
        '--input-file',
        default='',
        metavar='LFN_OR_PFN',
        help=('Input file for --local-test. Accepts a bare /store/... LFN '
              '(xrootd redirector is added automatically) or a full PFN.'),
    )
    parser.add_argument(
        '--max-events',
        type=int, default=100,
        metavar='N',
        help='Number of events to process in --local-test mode (default: 100)',
    )
    parser.add_argument(
        '--run',
        action='store_true',
        help='Execute the cmsRun command instead of just printing it (requires CMSSW env)',
    )
    parser.add_argument(
        '--lumi-mask', '--recovery-lumi-mask',
        dest='recovery_lumi_mask',
        default='',
        metavar='JSON|golden',
        help=('Data.lumiMask. Default: none (all lumis). "golden" applies the year\'s golden '
              'JSON; a path applies that JSON, e.g. a recovery notFinishedLumis.json.'),
    )

    args   = parser.parse_args()
    year   = args.year
    cfg_yr = YEAR_CONFIG[year]
    lumi_mask = get_lumi_mask(args, cfg_yr)

    if (args.splitting == 'Automatic'
            and not AUTOMATIC_RUNTIME_MIN <= args.target_runtime <= AUTOMATIC_RUNTIME_MAX):
        sys.exit(f'ERROR: --target-runtime must be in [{AUTOMATIC_RUNTIME_MIN}, '
                 f'{AUTOMATIC_RUNTIME_MAX}] minutes for Automatic splitting.')

    sandbox_packages = [p.strip() for p in args.sandbox_packages.split(',') if p.strip()]
    if not args.no_slim_sandbox:
        install_sandbox_filter(sandbox_packages)
    if args.check_sandbox:
        sys.exit(check_sandbox(args))

    streams  = parse_stream_list(args.streams or None, year)
    eras     = parse_era_list(args.eras or None)
    datasets = build_dataset_list(year, streams, eras)

    if not datasets:
        print('ERROR: No datasets matched the given year/stream/era selection.')
        sys.exit(1)

    # Local test mode: use the first matching dataset, then exit
    if args.local_test:
        if len(datasets) > 1:
            print(f'NOTE: {len(datasets)} datasets matched; using the first one for the test.')
            print('      Narrow with --streams and --eras to target a specific dataset.\n')
        local_test(datasets[0], year, args)
        sys.exit(0)

    trial = make_trial_name(year, args.output_tag, args.ntuple_version)

    if not args.work_area:
        args.work_area = trial
    args.work_area = os.path.abspath(args.work_area)

    print('\n' + '='*70)
    print(f'  KUCMSNtupleizer - {year} Run3 MiniAOD JetMET submission')
    print('='*70)
    print(f'  Year           : {year}')
    print(f'  NTuple version : {args.ntuple_version}')
    print(f'  Trial name     : {trial}')
    print(f'  Global tag     : {cfg_yr["global_tag"]}')
    print(f'  Event filter   : {EVENT_FILTER}')
    print(f'  SV processing  : ON (doSV=True)')
    if lumi_mask is None:
        print(f'  Lumi JSON      : {NO_LUMI_MASK}  (all lumis)')
    elif args.recovery_lumi_mask != 'golden':
        print(f'  Lumi JSON      : {args.recovery_lumi_mask}  [RECOVERY]')
    else:
        print(f'  Lumi JSON      : {lumi_mask}')
    print(f'  Streams        : {", ".join(streams)}')
    print(f'  Eras           : {", ".join(eras) if eras else "all available"}')
    unit_label = {'Automatic': 'Target runtime (min)', 'LumiBased': 'Lumis/job',
                  'EventAwareLumiBased': 'Events/job', 'FileBased': 'Files/job'}[args.splitting]
    print(f'  Splitting      : {args.splitting} ({unit_label}: {units_per_job(args)})')
    print(f'  Max memory     : {args.max_memory} MB')
    if args.splitting != 'Automatic':
        print(f'  Max runtime    : {args.max_runtime} min')
    print(f'  Sandbox        : '
          + ('full release area' if args.no_slim_sandbox else ', '.join(sandbox_packages) + ' only'))
    print(f'  Work area      : {args.work_area}')
    print(f'  Output base    : {STORAGE_BASE}/{trial}/')
    print(f'\n  Datasets ({len(datasets)}):')
    for ds in datasets:
        print(f'    {ds}')
    print()

    if args.max_jobs > 0:
        check_job_count(datasets, args)

    if args.dry_run:
        print('[DRY RUN] Printing configs below - no jobs will be submitted.\n')
    elif not args.yes:
        try:
            answer = input('Submit all jobs? [y/N] ').strip().lower()
        except (EOFError, KeyboardInterrupt):
            print('\nAborted.')
            sys.exit(0)
        if answer != 'y':
            print('Aborted.')
            sys.exit(0)

    failed = [ds for ds in datasets if not submit_dataset(ds, year, trial, args)]

    if failed:
        print(f'\nDone, {len(failed)} of {len(datasets)} dataset(s) NOT submitted:')
        for ds in failed:
            print(f'    {ds}')
        sys.exit(1)
    print('\nDone.')


if __name__ == '__main__':
    main()
