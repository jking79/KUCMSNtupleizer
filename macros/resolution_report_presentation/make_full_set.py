#!/usr/bin/env python3
"""Build the full plot-family gallery from report-selected resolution fits."""
import collections
import argparse
import csv
import html
import math
import re
import sys
from pathlib import Path

import make_prototypes as style  # Also refreshes the three pinned review prototypes.
sys.path.insert(0, str(style.MACROS))


FAMILIES = [
    ("family_01_uncal_gain1", "Uncalibrated · Gain1Only", "SRO, DRO, and ZEE, split by EB and EE; uncalibrated and Gain1Only are the defaults."),
    ("family_02_gain1_chronus_vs_default", "Gain1Only · Chronus versus default", "SRO and DRO Chronus-calibrated and uncalibrated comparisons, split by EB and EE."),
    ("family_03_allgains_chronus_vs_default", "AllGains · Chronus versus default", "SRO and DRO Chronus-calibrated and uncalibrated comparisons using AllGains, split by EB and EE."),
    ("family_04_chronus_gain1_vs_allgains", "Chronus · Gain1Only versus AllGains", "SRO and DRO Chronus-calibrated comparisons, split by EB and EE."),
    ("family_05_chronus_allgains_eb_ee", "Chronus · AllGains · EB versus EE", "SRO and DRO comparisons across EB and EE."),
    ("family_06_ecal_dpg_eb", "ECAL DPG · EB SRO/DRO/ZEE", "EB-only, uncalibrated, Gain1Only SRO, DRO, and ZEE comparison."),
    ("family_07_ecal_dpg_chronus_eb", "ECAL DPG · EB SRO/DRO/ZEE · Chronus", "EB-only, Chronus-calibrated, Gain1Only SRO, DRO, and ZEE comparison."),
]


def era_description(tag):
    match = re.search(r"(?:eg_)(16|17|18|22|23|24|25|26)", tag)
    if not match:
        raise ValueError(f"Could not determine year from dataset tag: {tag}")
    short = match.group(1)
    year = 2000 + int(short)
    if year <= 2018:
        era = f"{year} UL"
        if "_ABC_" in tag:
            era += " ABC"
        elif "_D_" in tag:
            era += " D"
        production = "MiniAODv2"
    elif year in (2022, 2023):
        era = str(year)
        production = "19Dec2023"
    elif year == 2024:
        era = str(year)
        production = "MINIv6NANOv15"
    else:
        era = f"{year} Prompt"
        production = "Prompt"
    if year in (2025, 2026):
        time_basis = cc_time_label(tag)
        first_line = f"{era} · {time_basis}"
    else:
        first_line = era if production == "Prompt" else f"{era} · {production}"
    slug = re.sub(r"[^A-Za-z0-9]+", "_", era).strip("_")
    return year, era, production, first_line, slug


def cc_time_label(dataset_tag):
    """Keep the CC-time input distinct from the calibration-state selection."""
    if "uncorr" in dataset_tag.lower():
        return "UnCC"
    return "CC"


def load_eras():
    eras = collections.defaultdict(dict)
    for hist, fitrow in style.audit.items():
        if fitrow.get("processing_status") != "success":
            continue
        era_key = (int(fitrow["run_start"]), int(fitrow["run_end"]), fitrow["dataset_tag"])
        bin_files = list(style.REPORT.glob(f"{hist}_NSC_resfit_resolution_bin_results.csv"))
        if len(bin_files) != 1:
            raise RuntimeError(f"Expected one bin-results CSV for {hist}, found {len(bin_files)}")
        key = (fitrow["pair_type"], fitrow["gain_selection"], fitrow["calibration_state"], fitrow["region"])
        eras[era_key][key] = (fitrow, style.read_rows(bin_files[0]))
    return eras


def fit_points_with_errors(points, initial):
    """Refit selected points and return parameters, errors, and fit quality."""
    from ROOT import TF1, TGraphErrors
    from resolution_fit_full_summary_report import _body_chi2
    graph = TGraphErrors(len(points))
    for index, (x, y, error) in enumerate(points):
        graph.SetPoint(index, x, y)
        graph.SetPointError(index, 0.0, max(error, 1e-9))
    low, high = min(p[0] for p in points), max(p[0] for p in points)
    if not high > low > 0:
        return None
    function = TF1("presentation_cc_refit", "sqrt((([0]*[0])/(x*x))+(2*[1]*[1])+([2]*[2]/x))", low, high)
    initial = [max(float(v), 1e-4) for v in initial]
    function.SetParameters(*initial)
    limits = (max(100.0, 4*initial[0]), max(2.0, 4*initial[1]), max(10.0, 4*initial[2]))
    for i, upper in enumerate(limits):
        function.SetParLimits(i, 0.0, upper)
    try:
        result = graph.Fit(function, "QSN")
        status = int(result)
        covariance = int(result.Get().CovMatrixStatus())
    except Exception:
        return None
    parameters = tuple(float(function.GetParameter(i)) for i in range(3))
    errors = tuple(float(function.GetParError(i)) for i in range(3))
    at_limit = any(value <= 1e-5*max(1.0, abs(value), abs(limit)) or
                   value >= limit-1e-5*max(1.0, abs(value), abs(limit))
                   for value, limit in zip(parameters, limits))
    if status or covariance < 2 or at_limit or not all(math.isfinite(v) for v in parameters+errors):
        return None
    return parameters, errors, _body_chi2(parameters, points)


def load_base_cc(eras, summary_path):
    """Load only the newest 2025/26 CC tags from a batch-summary folder."""
    from resolution_fit_full_summary_report_v2 import selected_fit
    summary_path = Path(summary_path).expanduser().resolve()
    rows = list(csv.DictReader(summary_path.open(newline="")))
    candidates = collections.defaultdict(list)
    for row in rows:
        tag = row.get("dataset_tag", "")
        if row.get("processing_status") == "success" and not tag.lower().startswith("uncorr_"):
            match = re.search(r"eg_(25|26)_", tag)
            if match:
                candidates[match.group(1)].append(row)
    # A single tag per year avoids mixing reprocessed inputs from the same era.
    chosen_tags = {}
    for year, year_rows in candidates.items():
        tags = sorted({r["dataset_tag"] for r in year_rows})
        chosen_tags[year] = max(tags, key=lambda t: (re.search(r"_v(\d+)", t).group(1) if re.search(r"_v(\d+)", t) else "", t))
    audit_rows = []
    for row in rows:
        tag = row.get("dataset_tag", "")
        match = re.search(r"eg_(25|26)_", tag)
        if not match or chosen_tags.get(match.group(1)) != tag or row.get("processing_status") != "success":
            continue
        bin_path = summary_path.parent / Path(row["bin_csv_file"]).name
        if not bin_path.is_file():
            raise RuntimeError(f"Missing bin-results CSV: {bin_path}")
        bins = list(csv.DictReader(bin_path.open(newline="")))
        points = []
        for item in bins:
            try:
                x, y, error = (float(item[k]) for k in ("x_center", "sigma_fitted_scatter_nsc", "sigma_fitted_scatter_nsc_error"))
            except (ValueError, TypeError, KeyError):
                continue
            if all(math.isfinite(v) for v in (x, y, error)) and x > 0 and y > 0 and error > 0:
                points.append((x, y, error))
        if len(points) < 4:
            continue
        params = tuple(float(row.get(f"fitted_scatter_nsc_{k}", "nan")) for k in ("noise", "constant", "stochastic"))
        errors = tuple(float(row.get(f"fitted_scatter_nsc_{k}_error", "nan")) for k in ("noise", "constant", "stochastic"))
        fit_used = "inclusive_report_fit"
        if row.get("fitted_scatter_nsc_valid") != "1" or not all(math.isfinite(v) for v in params+errors):
            # Recover the one failed inclusive fit directly from its bin points.
            seed = tuple(float(row.get(f"model_aware_nsc_{k}", "nan")) for k in ("noise", "constant", "stochastic"))
            recovered = fit_points_with_errors(points, seed) if all(math.isfinite(v) for v in seed) else None
            if not recovered:
                print(f"Skipping unusable fit: {row['hist_name']}")
                continue
            params, errors, _ = recovered
            fit_used = "inclusive_bin_refit"
        selection_row = dict(row)
        selection_row.update({f"fitted_scatter_nsc_{k}": str(v) for k, v in zip(("noise", "constant", "stochastic"), params)})
        selected, excluded = selected_fit(selection_row, bins)
        if excluded:
            body_fit = fit_points_with_errors(points[:-excluded], selected)
            if body_fit:
                params, errors, _ = body_fit
                fit_used = "tail_excluded_body_refit"
            else:
                excluded = 0
        fitrow = dict(row)
        fitrow.update({"processing_status": "success", "fit_used": fit_used,
                       "excluded_tail_bins": str(excluded),
                       "fit_noise_N": str(params[0]), "fit_noise_N_error": str(errors[0]),
                       "fit_constant_C": str(params[1]), "fit_constant_C_error": str(errors[1]),
                       "fit_stochastic_S": str(params[2]), "fit_stochastic_S_error": str(errors[2]),
                       "selection_source": "resolution_fit_full_summary_report_v2 selection; CC batch fit"})
        era_key = (int(row["run_start"]), int(row["run_end"]), tag)
        key = (row["pair_type"], row["gain_selection"], row["calibration_state"], row["region"])
        eras[era_key][key] = (fitrow, list(csv.DictReader(bin_path.open(newline=""))))
        audit_rows.append(fitrow)
    if audit_rows:
        audit_path = style.HERE / "fit_selection_audit_CC.csv"
        fields = list(audit_rows[0])
        with audit_path.open("w", newline="") as output:
            writer = csv.DictWriter(output, fieldnames=fields, extrasaction="ignore")
            writer.writeheader(); writer.writerows(audit_rows)
    print("Loaded CC tags:", ", ".join(f"20{year}={tag}" for year, tag in sorted(chosen_tags.items())))


def label_pair_calibration(pair, cali):
    return pair + (" Chronus" if cali == "Cali" else "")


def family_plots(era_records):
    plots = []

    def add(slug, region, subtitle, specs, xmax):
        curves = []
        for key, label, pair, gain, cali, reg in specs:
            record = era_records.get((pair, gain, cali, reg))
            if record is None:
                return
            curves.append((key, label, record))
        plots.append((slug, region, subtitle, curves, xmax))

    for region in ("EB", "EE"):
        add("family_01_uncal_gain1", region, region,
            [(pair, pair, pair, "Gain1Only", "NoCali", region) for pair in ("SRO", "DRO", "ZEE")], 1600)
        add("family_02_gain1_chronus_vs_default", region, region,
            [(f"{pair}_{cali}", label_pair_calibration(pair, cali), pair, "Gain1Only", cali, region)
             for pair in ("SRO", "DRO") for cali in ("Cali", "NoCali")], 1600)
        add("family_03_allgains_chronus_vs_default", region, region,
            [(f"{pair}_{cali}", label_pair_calibration(pair, cali), pair, "AllGains", cali, region)
             for pair in ("SRO", "DRO") for cali in ("Cali", "NoCali")], 3200)
        add("family_04_chronus_gain1_vs_allgains", region, region,
            [(f"{pair}_{gain}", pair + (" AllGains" if gain == "AllGains" else ""), pair, gain, "Cali", region)
             for pair in ("SRO", "DRO") for gain in ("Gain1Only", "AllGains")], 3200)
    add("family_05_chronus_allgains_eb_ee", "EB_EE", "Chronus · AllGains",
        [(f"{pair}_{region}_Cali", f"{pair} {region}", pair, "AllGains", "Cali", region)
         for pair in ("SRO", "DRO") for region in ("EB", "EE")], 3200)
    add("family_06_ecal_dpg_eb", "EB", "EB",
        [(pair, pair, pair, "Gain1Only", "NoCali", "EB") for pair in ("SRO", "DRO", "ZEE")], 800)
    add("family_07_ecal_dpg_chronus_eb", "EB", "EB",
        [(pair, pair + " Chronus", pair, "Gain1Only", "Cali", "EB") for pair in ("SRO", "DRO", "ZEE")], 800)
    return plots


def html_caption(era_label, subtitle, curves, dataset_tag):
    parts = [f"{era_label} · {subtitle}" if subtitle != era_label else era_label]
    match = re.search(r"(?:eg_)(25|26)", dataset_tag)
    if match:
        parts.append(f"Uses {cc_time_label(dataset_tag)}.")
    excluded = []
    for _, label, record in curves:
        count = int(record[0].get("excluded_tail_bins", 0))
        if count:
            excluded.append(f"{label} ({count})")
    if excluded:
        parts.append("High-energy points inconsistent with the fit body were excluded for " + ", ".join(excluded) + "; they remain visible as same-color crosses.")
    refitted = [label for _, label, record in curves if record[0].get("fit_used") == "inclusive_bin_refit"]
    if refitted:
        parts.append("The invalid batch NSC fit was refit from the valid resolution-bin points for " + ", ".join(refitted) + ".")
    return "<br>".join(html.escape(part) for part in parts)


def build_gallery(generated, eras):
    grouped = collections.defaultdict(lambda: collections.defaultdict(list))
    for item in generated:
        grouped[item["family"]][item["era_key"]].append(item)
    nav = ['<nav class="family-nav"><strong>Full set · jump to family:</strong>']
    sections = ['<!-- FULL_SET_GALLERY_START -->', '<h2>Full plot set · grouped by family</h2>',
                '<p>Each family contains plots for complete Run 2 and Run 3 era records. Production labels appear inside the plot. Tail-excluded high-energy points retain their series colors and use crosses; captions identify those fits. For 2025 and 2026, CC and UnCC identify the input time basis, separately from the Chronus calibration state. Selected-fit records are linked below.</p>']
    for slug, title, description in FAMILIES:
        nav.append(f'<a href="#{slug}">{html.escape(title)}</a>')
        family_items = grouped.get(slug, {})
        total = sum(len(v) for v in family_items.values())
        sections.append(f'<section class="plot-family" id="{slug}"><h3>{html.escape(title)} <span class="tag">{total} plots</span></h3><p>{html.escape(description)}</p>')
        for era_key in sorted(family_items, key=lambda k: (int(k[0]), k[2])):
            year, era_label, production, first_line, era_slug = era_description(era_key[2])
            items = family_items[era_key]
            sections.append(f'<details class="era-group"><summary>{html.escape(first_line)} · {len(items)} plot(s)</summary><div class="grid">')
            for item in items:
                rel = item["relative_path"]
                name = html.escape(item["title"])
                caption = html_caption(item["era_label"], item["subtitle"], item["curves"], era_key[2])
                sections.append(f'<figure><a href="{rel}.pdf"><img loading="lazy" src="{rel}.png" alt="{name}"></a><figcaption><strong>{name}</strong><br>{caption}<br><a href="{rel}.pdf">PDF</a></figcaption></figure>')
            sections.append('</div></details>')
        sections.append('</section>')
    nav.append('</nav>')
    sections.append('<!-- FULL_SET_GALLERY_END -->')
    page = style.HERE / "index.html"
    text = page.read_text()
    start, end = '<!-- FULL_SET_GALLERY_START -->', '<!-- FULL_SET_GALLERY_END -->'
    if start in text and end in text:
        before = text.split(start)[0]
        after = text.split(end, 1)[1]
        text = before + after
    marker = '<h2>Working plots · reference only</h2>'
    css = '.family-nav{position:sticky;top:0;z-index:5;display:flex;flex-wrap:wrap;gap:10px;align-items:center;padding:10px 12px;background:#fff;border:1px solid var(--line);border-radius:8px;margin:20px 0}.family-nav a{color:var(--blue);font-size:14px}.plot-family{padding-top:8px}.plot-family h3{font-size:19px;margin:26px 0 5px}.era-group{margin:10px 0;border:1px solid var(--line);border-radius:8px;background:#fff}.era-group summary{cursor:pointer;padding:11px 14px;font-weight:650}.era-group .grid{padding:0 12px 12px}.plot-family .tag{float:right}.plot-family p{margin-top:4px}'
    text = text.replace('</style>', css + '\n</style>')
    block = '\n'.join(sections[:3] + nav + sections[3:]) + '\n'
    if marker not in text:
        raise RuntimeError("Could not find gallery insertion point in index.html")
    text = text.replace(marker, block + marker, 1)
    page.write_text(text)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--family", choices=[slug for slug, _, _ in FAMILIES],
                        help="Render only this family while refreshing the complete gallery.")
    parser.add_argument("--year", type=int, choices=range(2016, 2027), action="append",
                        help="Render only this year (repeat for multiple years) while refreshing the complete gallery.")
    parser.add_argument("--base-cc-summary", help="Add the newest 2025/2026 CC-time records from a batch resolution_fit_summary.csv.")
    args = parser.parse_args()
    eras = load_eras()
    if args.base_cc_summary:
        load_base_cc(eras, args.base_cc_summary)
    cc_bases_by_year = collections.defaultdict(set)
    for era_key in eras:
        year, _, _, _, _ = era_description(era_key[2])
        if year in (2025, 2026):
            cc_bases_by_year[year].add(cc_time_label(era_key[2]))
    generated = []
    rendered = 0
    for era_key, era_records in sorted(eras.items(), key=lambda item: (item[0][0], item[0][2])):
        year, era_label, production, first_line, era_slug = era_description(era_key[2])
        if year in (2025, 2026) and len(cc_bases_by_year[year]) > 1:
            basis_slug = cc_time_label(era_key[2]).replace(" CC time", "").replace(" ", "_")
            era_slug = f"{era_slug}_{basis_slug}"
        run_text = "Run 2 (13 TeV)" if era_key[0] < 350000 else "Run 3 (13.6 TeV)"
        for plot_slug, region, second_line, curves, xmax in family_plots(era_records):
            filename = f"{plot_slug}/{era_slug}_{region}"
            year_selected = args.year is None or year in args.year
            family_selected = args.family is None or plot_slug == args.family
            if year_selected and family_selected:
                subtitle = f"{first_line}\n{second_line}"
                style.make_plot(filename, curves, subtitle, run_text, xmax_override=xmax)
                rendered += 1
            generated.append({
                "family": plot_slug,
                "era_key": era_key,
                "era_label": era_label,
                "subtitle": second_line,
                "title": f"{first_line if year in (2025, 2026) else era_label} · {second_line}",
                "relative_path": f"plots/{filename}",
                "curves": curves,
            })
    build_gallery(generated, eras)
    print(f"Rendered {rendered} plots; refreshed gallery with {len(generated)} plots across {len(FAMILIES)} families and {len(eras)} era records.")


if __name__ == "__main__":
    main()
