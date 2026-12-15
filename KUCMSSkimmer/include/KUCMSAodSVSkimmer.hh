//////////////////////////////////////////////////////////////////////
// -*- C++ -*-
//
//
// Original Author:  Jack W King III
//         Created:  Wed, 27 Jan 2021 19:19:35 GMT
//
//////////////////////////////////////////////////////////////////////

//--------------------   hh file -------------------------------------------------------------
//---------------------------------------------------------------------------------------------

//#include "KUCMSItemManager.hh"
#include "KUCMSBranchManager2.hh"

#include "RestFrames/RestFrames.hh"
#include "BayesianClustering/BayesianClustering.hh"

//#include "KUCMSHelperBaseClass.hh"
//#include "KUCMSRootHelperBaseClass.hh"
#include "KUCMSHelperFunctions.hh"
#include "KUCMSRootHelperFunctions.hh"


//#include "KUCMSEcalDetIDFunctions.hh"
#include "KUCMS_TimeCalibration.hh"

#include "KUCMSNtuple_base_v32_triggerstudies.h"
////#include "KUCMSNtuple_base_v30.h"
////#include "KUCMSNtuple_base_v30_noSV.h"

#include "MaterialVeto.h"

#include<Math/Vector3D.h>
#include<Math/Vector3Dfwd.h>

#ifndef KUCMSAodSkimmer_header
#define KUCMSAodSkimmer_header

//--------------------------------------------------------------------------------------------------------------------------------------
// KUCMSAodSkimmer class ---------------------------------------------------------------------------------------------------------------
//--------------------------------------------------------------------------------------------------------------------------------------

//#define DEBUG true
#define DEBUG false

using namespace RestFrames;

#define n1dHists 512
#define n2dHists 512
#define n3dHists 16
#define nEBEEMaps 36

struct globalEventVars {

  ItemManager<std::vector<float>> fvects;
  ItemManager<uInt> cnts;
  ItemManager<float> fvars;

};

//class KUCMSAodSkimmer : public root_base_v16 {
class KUCMSAodSkimmer : public llpgtree {

  public:

  //KUCMSAodSkimmer();
  KUCMSAodSkimmer( bool doLocal = false );

  ~KUCMSAodSkimmer();

  void kucmsAodSkimmer( std::string infile, std::string outfilename);
  void kucmsAodSkimmer_Filelist( std::string eosdir, std::string infilelist, std::string outfilename);
  void kucmsAodSkimmer_listsOfLists( std::string eosdir, std::string infilelist, std::string outfilename );
  void kucmsAodSkimmer_local( std::string listdir, std::string eosdir, std::string infilelist, std::string outfilename );

  int ProcessFilelistOfLists(string eosdir, vector<string> processed_strings, TChain*& fInTree, TChain*& fInConfigTree);
  int ProcessFilelist(string eosdir, string infilename, TChain*& fInTree, TChain*& fInConfigTree);
  int ProcessFile(string infilename, TChain*& fInTree, TChain*& fInConfigTree);

  void ProcessMainLoop( TChain* fInTree, TChain* fInConfigTree );
  void ProcessConfigTree( TChain* fInConfigTree );
  void ProcessConfigFile();
  const std::pair<float,float>& lookupConfigData( const std::string& dataSetKey );
  void fillConfigTree( TTree* fOutTree );
  void loadBranchMaskFile();
  void applyBranchMask();
  void printBranchMaskSummary();

  void initHists();
  bool eventLoop( Long64_t entry );
  void startJobs();
  void endJobs();

  // Class varibles accessors

  void SetEventRange(int evti, int evtj){ _evti = evti; _evtj = evtj;}
  void SetDataSetKey(string key){ dataSetKey = key; }
  void SetCrossSection(float xsec){ xsctn = xsec; }
  void SetGluinoMass(float glumass){ gmass = glumass; }
  void SetN2Mass(float n2mass){ xmass = n2mass; }
  void SetMCType(int type){ mctype = type; }
  void SetUseFastSimRawAmplitudeTimeModel( bool setting ){
    useFastSimRawAmplitudeTimeModel = setting;
    if( timeCali ) timeCali->setUseAmplitudeOverSqrt2( !setting );
  }
  bool GetUseFastSimRawAmplitudeTimeModel() const { return useFastSimRawAmplitudeTimeModel; }
  void SetTimeCalibrationTag(string ttag){ tctag = ttag; }
  void SetMCWeight(float w){ mcwgt = w; }

  void SetGenInfoFlag( bool f ){ hasGenInfoFlag = f; }
  void SetNoSVorPhoFlag( bool f ){ noSVorPhoFlag = f; }
  void SetGJetEvents( bool f = true ){ gJetEvents = f; }
  void SetUseEvtGenWgtFlag( bool f ){ useEvtGenWgtFlag = f; }
  void SetGenSigPerfectFlag( bool f ){ genSigPerfectFlag = f; }
  void SetDoBHC( bool f ){ doBHC = f; }
  void SetOutFileName( std::string  ofn ){ outFileName = ofn; }
  void SetDoSV( bool f ){ doSVs = f; }
  void SetLocalSkip( int skip ){ localSkip = skip; }
  void SetUseUnCC( bool f ){ useUnCC = f; }
  void SetIsCC( bool f ){ isCC = f; }
  void SetDoSlimmed( bool f ){ doSlimmed = f; }
  void SetDoLocalTimeCali( bool f ){ useLocalTimeCali = f; }
  void SetBranchMaskFile( std::string f ){ branchMaskFile = f; useBranchMask = !f.empty(); }
  void SetSystematic( std::string f ){ systematicName = f; }
  void SetDxySigScale( std::string mode, float deltaM );

  // set branches

  void setOutputBranches( TTree* fOutTree );
  void setEvtVarMetBranches( TTree* fOutTree );
  void setTrackBranches( TTree* fOutTree );
  void setEcalBranches( TTree* fOutTree );
  void setGenBranches( TTree* fOutTree );
  void setPhotonBranches( TTree* fOutTree );
  void setRJRBranches( TTree* fOutTree );
  void setRJRISRBranches( TTree* fOutTree );
  void setElectronBranches( TTree* fOutTree );
  void setJetsBranches( TTree* fOutTree );
  void setMuonsBranches( TTree* fOutTree );
  void setSVBranches( TTree* fOutTree );
  void setBCBranches( TTree* fOutTree );
  void setTSBranches( TTree* fOutTree );

  // object processing & selection

  void processTracks();
  void processEvntVars();
  void processRechits();
  void processRechitsHist();
  void processGenParticles();
  void processCalojets();
  void processPhotons();
  void processElectrons();
  void processMuons();
  void processJets();
  void processMet();
  void processSV();

  // Run the standard topology. type=0 uses photon-adjusted MET; type=1 uses
  // nominal MET. newEvent controls branch clearing when multiple RJR variants
  // are evaluated for one event.
  void processRJR( int type, bool newEvent );
  // Run the ISR-aware topology with a dedicated visible ISR frame.
  void processRJRISR();
  void processBHCPhotons();
  void processBHCJets();
  void processTimeSig();

  // Reduce visible-object multiplicity before loading the combinatoric group;
  // RestFrames then searches assignments over the reduced collection.
  std::vector< TLorentzVector > BinaryMerge( const std::vector< TLorentzVector > & rjr_jets, int Nmax );
  void BinaryMergeInPlace( std::vector<TLorentzVector>& jets, int Nmax );

  // TSig functions
  //float getTimeSig( int scIndex );
  //float getTimeSig( const std::vector<int>& scIndexs, float& num, float& denom );
  float getTimeSig( const std::vector<int>& scIndexs, float& num, float& denom, const std::vector<float>& eledelay = {} );
  float getTimeSig( int scIndex, float& num, float& denom, float syst = 0.f, const map<unsigned int, float>& rhIdToBHCw  = {});
  float getTimeSig( const vector<vector<unsigned int>>& rhids );
  void setMCTargetResTag( std::string tag ){ mctrtag = tag; };

  void MakePhotonIsoMap(int phoidx, map<string, double>& isomap);
  // object quality functions

  int getPhoQuality( int it );
  int getJetQuality( int it );

  // good Lumisection check
  std::map<int, std::vector<std::map<int, int>>> lumiData;
  void loadLumiJson( std::string infile, bool verbose = false );
  bool isValidLumisection( int run, int lumi );

  // event processing and selection
  bool eventSelection();

  // histogram and recdhit map varibles & functions
  TH1D *hist1d[n1dHists];
  TH2D *hist2d[n2dHists];
  TH3D *hist3d[n3dHists];

  int nMaps;
  bool fMap[nEBEEMaps];
  TH2D *ebeeMapP[nEBEEMaps], *ebeeMapT[nEBEEMaps], *ebeeMapR[nEBEEMaps];
  void makeEBEEMaps( int phoit );
  void makeEBEEMaps( std::vector<unsigned int> rhcol );
  bool useEvtWgt;

  // aod skimmer helper functions & varibles

  //std::map<UInt_t,DetIDStruct> DetIDMap;
  KUCMS_TimeCalibration* timeCali;

  bool inHEMRegion( float eta, float phi );
  int getRhIdx( uInt rhDetID );
  uInt getLeadRhID( std::vector<uInt> recHitIds );
  float clstrR9( std::vector<uInt> recHitIds );
  std::vector<float> getRhGrpTimes( std::vector<uInt> rechitids );
  std::vector<float> getRhGrpEnergies( std::vector<uInt> rechitids );
  std::vector<float> getRhGrpEigenFromAngles( std::vector<uInt> rechitids );
  std::vector<float> getLeadTofRhTime( std::vector<uInt> recHitIds, double vtxX, double vtxY, double vtxZ );
  std::vector<float> getRhGrpEigen_sph( std::vector<float> times, std::vector<uInt> rechitids );

  // Standard RestFrames topology and analysis groups:
  // LAB -> S -> {X2a, X2b}; X2a/b -> {X1a/b, Ja/b}; Ja/b -> {J1, J2}.

  LabRecoFrame* LAB;
  DecayRecoFrame* S;
  DecayRecoFrame*	X2a;
  DecayRecoFrame* X2b;
  DecayRecoFrame* Ja;
  DecayRecoFrame* Jb;
  //VisibleRecoFrame* Ja;
  //VisibleRecoFrame* Jb;
  VisibleRecoFrame* J1a;
  VisibleRecoFrame* J1b;
  VisibleRecoFrame* J2a;
  VisibleRecoFrame* J2b;
  InvisibleRecoFrame* X1a;
  InvisibleRecoFrame* X1b;

  InvisibleGroup* INV;
  SetMassInvJigsaw* InvM;
  SetRapidityInvJigsaw* InvEta;
  MinMassesSqInvJigsaw* InvSplit;

  CombinatoricGroup* COMB_J;
  MinMassesSqCombJigsaw* CombSplit_J;
  MinMassesCombJigsaw* CombSplit_Ja;
  MinMassesCombJigsaw* CombSplit_Jb;

  // ISR-aware RestFrames topology:
  // LAB_c -> {CM_c, ISR_c}; CM_c -> S_c -> {X2a_c, X2b_c}.
  // The X2 branches retain the same invisible and visible substructure.

  LabRecoFrame* LAB_c;
  DecayRecoFrame* CM_c;
  DecayRecoFrame* S_c;
  DecayRecoFrame* X2a_c;
  DecayRecoFrame* X2b_c;
  DecayRecoFrame* Ja_c;
  DecayRecoFrame* Jb_c;
  VisibleRecoFrame* ISR_c;
  VisibleRecoFrame* J1a_c;
  VisibleRecoFrame* J1b_c;
  VisibleRecoFrame* J2a_c;
  VisibleRecoFrame* J2b_c;
  InvisibleRecoFrame* X1a_c;
  InvisibleRecoFrame* X1b_c;

  InvisibleGroup* INV_c;
  SetMassInvJigsaw* InvM_c;
  SetRapidityInvJigsaw* InvEta_c;
  MinMassesSqInvJigsaw* InvSplit_c;

  CombinatoricGroup* COMB_J_c;
  MinMassesCombJigsaw* CombSplit_ISR_c;
  MinMassesSqCombJigsaw* CombSplit_J_c;
  MinMassesCombJigsaw* CombSplit_Ja_c;
  MinMassesCombJigsaw* CombSplit_Jb_c;

  // BHCish

  ClusterAnalyzer _ca;

  // config vars

  std::string dataSetKey;
  float xsctn;
  float gmass;
  float xmass;
  float mcwgt;
  int mctype;
  std::string tctag;
  std::string mctrtag;

  bool genSigPerfectFlag;
  bool noSVorPhoFlag;
  bool gJetEvents;
  bool useEvtGenWgtFlag;
  bool hasGenInfoFlag;
  bool doBHC;
  bool doSVs;

  bool useUnCC;
  bool isCC;
  bool doSlimmed;
  bool useBranchMask;
  std::string branchMaskFile;
  std::vector<std::string> branchMaskPatterns;

  bool useLocalTimeCali;
  bool useFastSimRawAmplitudeTimeModel;

  // input tree, paths, and file names

  std::string disphoTreeName;
  std::string configTreeName;
  std::string inFilePath;
  std::string inFileName;
  std::string listDirPath;
  std::string eosDirPath;
  std::string outFileName;
  std::string systematicName;

  // FastSim dxySig correction (SV branches): s(deltaM) applied to dxySig = dxy/dxyError.
  // deltaM is mN2-mN1 (LLP-LSP splitting), passed in from skim_submit.py which already
  // parses it from the sample name. See SetDxySigScale() for the calibration itself.
  std::string dxySigScaleMode;
  float dxySigScaleDeltaM;
  float dxySigScaleFactor;

  // event varibles

  enum objID { Base, Loose, Tight };
  enum tSigID { Early, Prompt, Late };

  globalEventVars gEvtVar;
  ItemManager<std::vector<float>> geVects;
  ItemManager<uInt> geCnts;
  ItemManager<float> geVars;

  std::map<std::string,int> cutflow;
  std::map<std::string,int> configCnts;
  std::map<std::string,float> configWgts;
  std::map<std::string, std::pair<float,float>> configData;

  std::map<UInt_t, pair<int,int>> _detidmap;
  uInt nEvents, nSelectedEvents;
  int _evti, _evtj;
  float sumEvtGenWgt;

  //condor v local varibles
  bool isLocal;
  int localSkip;

  // hem veto
  bool hasHemObj;
  //std::map< std::string, bool > hemBits;
  ItemManager<bool> hemBits;

  std::vector<bool> allphoBaseline;
  std::vector<bool> correctedPhotonExcluded;
  std::vector<float> allphowtime;
  std::vector<float> allphominjetdr;
  std::vector<float> alljetwtime;
  std::vector<float> alljetpixwtime;
  std::vector<int> diJetIndex;
  std::vector<int> gammaJetIndex;
  std::vector<bool> phoJetVeto;
  std::vector<bool> rhused;
  std::vector<float> rhispho;
  std::vector<float> rhisele;

  // BC informaiton passing
  std::vector<float> erh_corTime;
  std::vector<float> erh_timeRes;
  std::vector<bool> isBaseLinePho;
  std::vector<bool> isSelJet;
  std::map<unsigned int, int> rhIDtoIterMap;

  // Output Branch variables

  KUCMSBranchManager selEvtVars;
  KUCMSBranchManager selMet;
  KUCMSBranchManager selElectrons;
  KUCMSBranchManager selPhotons;
  KUCMSBranchManager selMuons;
  KUCMSBranchManager selJets;
  KUCMSBranchManager selRjrVars;
  KUCMSBranchManager selRjrIsrVars;
  KUCMSBranchManager selGenPart;
  KUCMSBranchManager selSV;
  KUCMSBranchManager selTracks;
  KUCMSBranchManager BHCPhoInfo;
  KUCMSBranchManager BHCJetInfo;
  KUCMSBranchManager TSPhoInfo;

  typedef std::vector<uInt> rhIdGroup;
  const int getOverLapCnt(const rhIdGroup x, const rhIdGroup y){ int c=0; int sx=x.size(); int sy=y.size();
    for( int a=0;a<sx;a++){for( int b=0;b<sy;b++){if(x[a]==y[b]){c++;break;}}} return c;}

  bool GetGJetsSel(int phoidx, bool passesPhotonID);
  bool GetDiJetsSel();


  //photon CR definitions
  int GetDetBkgCR(int phoidx);
  void TrackMatched(int scidx, double& best_dr);
  bool GetGJetsCR(int phoidx);
  bool GetDiJetsCR(int phoidx);
};

#endif
