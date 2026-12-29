//////////////////////////////////////////////////////////
// This class has been automatically generated on
// Wed Dec  2 15:32:17 2026 by ROOT version 6.26/11
// from TTree llpgtree/KUCMSNtuple
// found on file: ../SMS_2300_1300_1000_0p5/merged.root
//////////////////////////////////////////////////////////

#ifndef LoopingInterfaceSMS_h
#define LoopingInterfaceSMS_h

#include <TROOT.h>
#include <TChain.h>
#include <TFile.h>

// Header file for the classes stored in the TTree if any.
#include "vector"
using namespace std;
class LoopingInterfaceSMS {
public :
   TTree          *fChain;   //!pointer to the analyzed TTree or TChain
   Int_t           fCurrent; //!current Tree number in a TChain

// Fixed size dimensions of array or collections stored in the TTree if any.

   // Declaration of leaf types
   vector<float>   *GenVertex_dxy;
   vector<float>   *GenVertex_eta;
   vector<bool>    *GenVertex_isElectron;
   vector<bool>    *GenVertex_isHadronic;
   vector<bool>    *GenVertex_isMuon;
   vector<float>   *GenVertex_mass;
   UInt_t          GenVertex_nElectron;
   UInt_t          GenVertex_nHadronic;
   UInt_t          GenVertex_nMuon;
   UInt_t          GenVertex_nTotal;
   vector<unsigned int> *GenVertex_nTracks;
   vector<float>   *GenVertex_p;
   vector<bool>    *GenVertex_passSelection;
   vector<bool>    *GenVertex_passSelectionAndCuts;
   vector<float>   *GenVertex_phi;
   vector<float>   *GenVertex_pt;
   vector<float>   *GenVertex_px;
   vector<float>   *GenVertex_py;
   vector<float>   *GenVertex_pz;
   vector<float>   *GenVertex_x;
   vector<float>   *GenVertex_y;
   vector<float>   *GenVertex_z;
   vector<float>   *VertexTrack_SCDR;
   vector<float>   *VertexTrack_energySC;
   vector<bool>    *VertexTrack_isSignalElectron;
   vector<bool>    *VertexTrack_isSignalMuon;
   vector<bool>    *VertexTrack_isSignalTrack;
   vector<float>   *VertexTrack_pathLength;
   vector<float>   *VertexTrack_ratioPToEnergySC;
   vector<float>   *VertexTrack_shift3DAfterTrackRemoval;
   vector<float>   *VertexTrack_shiftDzAfterTrackRemoval;
   vector<float>   *VertexTrack_trackCompatibility;
   vector<float>   *VertexTrack_trackCosTheta;
   vector<float>   *VertexTrack_trackCosThetaAtCM;
   vector<unsigned int> *VertexTrack_trackIndex;
   vector<unsigned int> *VertexTrack_vertexIndex;
   vector<float>   *Vertex_chi2;
   vector<float>   *Vertex_cosTheta;
   vector<float>   *Vertex_cxx;
   vector<float>   *Vertex_cxy;
   vector<float>   *Vertex_cxz;
   vector<float>   *Vertex_cyy;
   vector<float>   *Vertex_cyz;
   vector<float>   *Vertex_czz;
   vector<float>   *Vertex_decayAngle;
   vector<float>   *Vertex_dxy;
   vector<float>   *Vertex_dxyError;
   vector<float>   *Vertex_eta;
   vector<int>     *Vertex_genVertexIndex;
   vector<bool>    *Vertex_isBronze;
   vector<bool>    *Vertex_isGold;
   vector<bool>    *Vertex_isSilver;
   vector<bool>    *Vertex_isUnique;
   vector<float>   *Vertex_mass;
   vector<float>   *Vertex_matchRatio;
   vector<float>   *Vertex_min3D;
   UInt_t          Vertex_nTotal;
   vector<unsigned int> *Vertex_nTracks;
   vector<float>   *Vertex_ndof;
   vector<int>     *Vertex_nearestGenVertexIndex;
   vector<float>   *Vertex_normalizedChi2;
   vector<float>   *Vertex_p;
   vector<bool>    *Vertex_passLooseElectronID;
   vector<bool>    *Vertex_passLooseID;
   vector<bool>    *Vertex_passLooseMuonID;
   vector<float>   *Vertex_phi;
   vector<float>   *Vertex_pt;
   vector<float>   *Vertex_px;
   vector<float>   *Vertex_py;
   vector<float>   *Vertex_pz;
   vector<float>   *Vertex_scMatchRatio;
   vector<int>     *Vertex_sumCharge;
   vector<float>   *Vertex_time;
   vector<float>   *Vertex_x;
   vector<float>   *Vertex_y;
   vector<float>   *Vertex_z;
   vector<float>   *ECALRecHit_energy;
   vector<unsigned int> *ECALRecHit_ID;
   vector<float>   *ECALRecHit_swCross;
   vector<float>   *ECALRecHit_0TOF;
   vector<float>   *ECALRecHit_pvTOF;
   vector<float>   *ECALRecHit_time;
   vector<float>   *ECALRecHit_timeError;
   vector<float>   *ECALRecHit_UnCorrTime;
   vector<float>   *ECALRecHit_amplitude;
   vector<float>   *ECALRecHit_ampres;
   vector<float>   *BeamSpot_X;
   vector<float>   *BeamSpot_Y;
   vector<float>   *BeamSpot_Z;
   vector<float>   *ECALRecHit_bsx;
   vector<float>   *ECALRecHit_bsy;
   vector<float>   *ECALRecHit_bsz;
   vector<float>   *ECALRecHit_eta;
   vector<bool>    *ECALRecHit_hasGS1;
   vector<bool>    *ECALRecHit_hasGS6;
   vector<bool>    *ECALRecHit_isDead;
   vector<bool>    *ECALRecHit_isDiWrd;
   vector<bool>    *ECALRecHit_isOOT;
   vector<bool>    *ECALRecHit_isOther;
   vector<bool>    *ECALRecHit_isPoor;
   vector<bool>    *ECALRecHit_isRecov;
   vector<bool>    *ECALRecHit_isTimeValid;
   vector<bool>    *ECALRecHit_isWrd;
   vector<float>   *ECALRecHit_phi;
   vector<float>   *ECALRecHit_precentUsed;
   vector<float>   *ECALRecHit_rhx;
   vector<float>   *ECALRecHit_rhy;
   vector<float>   *ECALRecHit_rhz;
   vector<float>   *SuperCluster_covEtaEta;
   vector<float>   *SuperCluster_covEtaPhi;
   vector<float>   *SuperCluster_covPhiPhi;
   vector<float>   *SuperCluster_energyRaw;
   vector<float>   *SuperCluster_etaWidth;
   vector<bool>    *SuperCluster_excluded;
   vector<bool>    *SuperCluster_seedIsEB;
   vector<bool>    *SuperCluster_isScEtaEB;
   vector<bool>    *SuperCluster_isScEtaEE;
   vector<bool>    *SuperCluster_isOot;
   vector<bool>    *SuperCluster_original;
   vector<float>   *SuperCluster_phiWidth;
   vector<float>   *SuperCluster_salp;
   vector<float>   *SuperCluster_smaj;
   vector<float>   *SuperCluster_smin;
   vector<int>     *SuperCluster_seediEtaOriX;
   vector<int>     *SuperCluster_seediPhiOriY;
   vector<unsigned int> *SuperCluster_nBasicClusters;
   vector<int>     *SuperCluster_ElectronIndx;
   vector<float>   *SuperCluster_energy;
   vector<float>   *SuperCluster_eta;
   vector<float>   *SuperCluster_clcx;
   vector<float>   *SuperCluster_clcy;
   vector<float>   *SuperCluster_clcz;
   Int_t           SuperCluster_nSuperCluster;
   vector<unsigned int> *SuperCluster_nRHXtals;
   vector<int>     *SuperCluster_ObjectPdgId;
   vector<float>   *SuperCluster_phi;
   vector<int>     *SuperCluster_PhotonIndx;
   vector<vector<float> > *SuperCluster_rhFracs;
   vector<vector<unsigned int> > *SuperCluster_rhIds;
   vector<unsigned int> *SuperCluster_XtalSeedID;
   vector<unsigned int> *SuperCluster_nHFXtals;
   vector<float>   *SuperCluster_SeedTime;
   vector<vector<int> > *SuperCluster_TrackIndx;
   vector<float>   *SuperCluster_x_calo;
   vector<float>   *SuperCluster_y_calo;
   vector<float>   *SuperCluster_z_calo;
   vector<float>   *Electron_DetaSCTV;
   vector<float>   *Electron_DphiSCTV;
   vector<float>   *Electron_energy;
   vector<float>   *Electron_eta;
   vector<int>     *Electron_genIdx;
   vector<int>     *Electron_genSigWZId;
   vector<int>     *Electron_genSigXMomId;
   vector<float>   *Electron_HOE;
   vector<bool>    *Electron_isLVeto;
   vector<bool>    *Electron_isLoose;
   vector<bool>    *Electron_isMedium;
   vector<bool>    *Electron_isPrompt;
   vector<bool>    *Electron_isVeto;
   vector<float>   *Electron_phi;
   vector<float>   *Electron_pt;
   vector<float>   *Electron_px;
   vector<float>   *Electron_py;
   vector<float>   *Electron_pz;
   vector<float>   *Electron_seedTOFTime;
   vector<float>   *Electron_Sieie;
   vector<float>   *Electron_trackz;
   vector<bool>    *Electron_Vdetaseed;
   vector<bool>    *Electron_Vdpscvc;
   vector<bool>    *Electron_Vhoec;
   vector<bool>    *Electron_Vmistrack;
   vector<bool>    *Electron_Vooemoop;
   vector<bool>    *Electron_VrelIsoWithEA;
   vector<bool>    *Electron_Vsieiec;
   vector<bool>    *Electron_hasGenMatch;
   vector<bool>    *Electron_isLWZP;
   Int_t           Electron_nElectrons;
   Int_t           Electron_nGenMatch;
   Int_t           Electron_nPrompt;
   Int_t           Electron_nSVMatched;
   Int_t           Electron_nSelElectrons;
   vector<bool>    *Electron_passConversionVeto;
   vector<bool>    *Electron_passPrompt;
   vector<int>     *Electron_scIndex;
   vector<bool>    *Electron_hasSVMatch;
   Bool_t          Flag_BadChargedCandidateFilter;
   Bool_t          Flag_BadChargedCandidateSummer16Filter;
   Bool_t          Flag_BadPFMuonDzFilter;
   Bool_t          Flag_BadPFMuonFilter;
   Bool_t          Flag_BadPFMuonSummer16Filter;
   Bool_t          Flag_CSCTightHalo2015Filter;
   Bool_t          Flag_CSCTightHaloFilter;
   Bool_t          Flag_CSCTightHaloTrkMuUnvetoFilter;
   Bool_t          Flag_EcalDeadCellBoundaryEnergyFilter;
   Bool_t          Flag_EcalDeadCellTriggerPrimitiveFilter;
   Bool_t          Flag_HBHENoiseFilter;
   Bool_t          Flag_HBHENoiseIsoFilter;
   Bool_t          Flag_HcalStripHaloFilter;
   Bool_t          Flag_METFilters;
   Bool_t          Flag_chargedHadronTrackResolutionFilter;
   Bool_t          Flag_ecalBadCalibFilter;
   Bool_t          Flag_ecalLaserCorrFilter;
   Bool_t          Flag_eeBadScFilter;
   Bool_t          Flag_globalSuperTightHalo2016Filter;
   Bool_t          Flag_globalTightHalo2016Filter;
   Bool_t          Flag_goodVertices;
   Bool_t          Flag_hcalLaserEventFilter;
   Bool_t          Flag_hfNoisyHitsFilter;
   Bool_t          Flag_muonBadTrackFilter;
   Bool_t          Flag_trkPOGFilters;
   Bool_t          Flag_trkPOG_logErrorTooManyClusters;
   Bool_t          Flag_trkPOG_manystripclus53X;
   Bool_t          Flag_trkPOG_toomanystripclus53X;
   Bool_t          HLT_PFMET100_PFMHT100_IDTight_v;
   Bool_t          HLT_PFMET120_PFMHT120_IDTight_PFHT60_v;
   Bool_t          HLT_PFMET120_PFMHT120_IDTight_v;
   Bool_t          HLT_PFMET130_PFMHT130_IDTight_v;
   Bool_t          HLT_PFMET140_PFMHT140_IDTight_v;
   Bool_t          HLT_PFMET90_PFMHT90_IDTight_v;
   Bool_t          HLT_PFMETNoMu100_PFMHTNoMu100_IDTight_v;
   Bool_t          HLT_PFMETNoMu120_PFMHTNoMu120_IDTight_PFHT60_v;
   Bool_t          HLT_PFMETNoMu120_PFMHTNoMu120_IDTight_v;
   Bool_t          HLT_PFMETNoMu130_PFMHTNoMu130_IDTight_v;
   Bool_t          HLT_PFMETNoMu140_PFMHTNoMu140_IDTight_v;
   Bool_t          HLT_PFMETNoMu90_PFMHTNoMu90_IDTight_v;
   Bool_t          HLT_Photon20_v;
   UInt_t          Evt_luminosityBlock;
   UInt_t          Evt_run;
   UInt_t          Evt_event;
   Float_t         Evt_fixedGridRhoAll;
   Float_t         Evt_fixedGridRhoFastjetAll;
   Float_t         Evt_fixedGridRhoFastjetAllCalo;
   Float_t         Evt_fixedGridRhoFastjetAllTmp;
   Float_t         Evt_fixedGridRhoFastjetCentral;
   Float_t         Evt_fixedGridRhoFastjetCentralCalo;
   Float_t         Evt_fixedGridRhoFastjetCentralChargedPileUp;
   Float_t         Evt_fixedGridRhoFastjetCentralNeutral;
   UInt_t          PV_npvs;
   Float_t         PV_x;
   Float_t         PV_y;
   Float_t         PV_z;
   vector<float>   *GenJet_energy;
   vector<float>   *GenJet_eta;
   vector<float>   *GenJet_mass;
   vector<float>   *GenJet_phi;
   vector<float>   *GenJet_pt;
   Float_t         Xa_energy;
   Float_t         Xa_eta;
   Float_t         Xa_mass;
   Float_t         Xa_Displacment;
   Float_t         Xa_p;
   UInt_t          Xa_pdgId;
   Float_t         Xa_phi;
   Float_t         Xa_pt;
   Float_t         Xa_vx;
   Float_t         Xa_vy;
   Float_t         Xa_vz;
   Float_t         Xa_beta;
   Float_t         Xa_ctau;
   Float_t         Xb_energy;
   Float_t         Xb_eta;
   Float_t         Xb_mass;
   Float_t         Xb_Displacment;
   Float_t         Xb_p;
   UInt_t          Xb_pdgId;
   Float_t         Xb_phi;
   Float_t         Xb_pt;
   Float_t         Xb_vx;
   Float_t         Xb_vy;
   Float_t         Xb_vz;
   Float_t         Xb_beta;
   Float_t         Xb_ctau;
   Int_t           Evt_fsType;
   vector<int>     *Gen_charge;
   vector<float>   *Gen_energy;
   vector<float>   *Gen_eta;
   vector<int>     *Gen_GMomPdgId;
   vector<bool>    *Gen_isLWZQ;
   vector<bool>    *Gen_isLWZX;
   vector<float>   *Gen_mass;
   vector<float>   *Gen_matchDe;
   vector<float>   *Gen_matchDr;
   vector<float>   *Gen_momDisplacment;
   vector<float>   *Gen_MomEnergy;
   vector<int>     *Gen_motherIdx;
   vector<int>     *Gen_MomPdgId;
   vector<float>   *Gen_MomPx;
   vector<float>   *Gen_MomPy;
   vector<float>   *Gen_MomPz;
   vector<float>   *Gen_MomVx;
   vector<float>   *Gen_MomVy;
   vector<float>   *Gen_MomVz;
   UInt_t          Gen_nTotal;
   vector<unsigned int> *Gen_pdgId;
   vector<float>   *Gen_phi;
   vector<float>   *Gen_pt;
   vector<float>   *Gen_px;
   vector<float>   *Gen_py;
   vector<float>   *Gen_pz;
   vector<int>     *Gen_status;
   vector<int>     *Gen_susEvtType;
   vector<int>     *Gen_susId;
   vector<float>   *Gen_vx;
   vector<float>   *Gen_vy;
   vector<float>   *Gen_vz;
   Float_t         Evt_genWgt;
   Bool_t          Evt_hasLWZQ;
   Bool_t          Evt_hasLWZX;
   Bool_t          Evt_isGG;
   Bool_t          Evt_isGH;
   Bool_t          Evt_isGZ;
   Bool_t          Evt_isHH;
   Bool_t          Evt_isZH;
   Bool_t          Evt_isZZ;
   Int_t           Evt_nLWZX;
   Int_t           Evt_nValidXs;
   Int_t           Evt_nXs;
   vector<float>   *Jet_area;
   vector<float>   *Jet_chEmEF;
   vector<float>   *Jet_chHEF;
   vector<float>   *Jet_chHM;
   vector<vector<unsigned int> > *Jet_drRhIds;
   vector<float>   *Jet_energy;
   vector<float>   *Jet_eta;
   vector<float>   *Jet_genJetLlpDr;
   vector<float>   *Jet_genDptMatch;
   vector<float>   *Jet_genDrMatch;
   vector<float>   *Jet_genEnergy;
   vector<float>   *Jet_genEta;
   vector<float>   *Jet_genImpactAngle;
   vector<int>     *Jet_genJetIdx;
   vector<int>     *Jet_genJetLlpId;
   vector<float>   *Jet_genJetLlpRp;
   vector<float>   *Jet_genPhi;
   vector<float>   *Jet_genPt;
   vector<float>   *Jet_genQrkLlpDr;
   vector<int>     *Jet_genQrkLlpId;
   vector<float>   *Jet_genQrkLlpRp;
   vector<float>   *Jet_genTOF;
   vector<float>   *Jet_genTime;
   vector<float>   *Jet_genTimeLLP;
   vector<int>     *Jet_idLoose;
   vector<int>     *Jet_idTight;
   vector<int>     *Jet_idTightLepVeto;
   vector<bool>    *Jet_passLegacyCoverage;
   vector<float>   *Jet_mass;
   vector<float>   *Jet_muEF;
   vector<float>   *Jet_muonSubtrDeltaEta;
   vector<float>   *Jet_muonSubtrDeltaPhi;
   vector<float>   *Jet_muonSubtrFactor;
   vector<float>   *Jet_muonSubtrRawEta;
   vector<float>   *Jet_muonSubtrRawPhi;
   vector<float>   *Jet_muonSubtrRawPt;
   vector<float>   *Jet_neEmEF;
   vector<float>   *Jet_neHEF;
   vector<float>   *Jet_neHM;
   vector<vector<unsigned int> > *Jet_egIndxs;
   vector<float>   *Jet_phi;
   vector<float>   *Jet_pt;
   vector<float>   *Jet_puIdDisc;
   vector<int>     *Jet_puIdLoose;
   vector<int>     *Jet_puIdMedium;
   vector<int>     *Jet_puIdTight;
   vector<float>   *Jet_rawFactor;
   vector<int>     *Jet_nConstituents;
   vector<float>   *PuppiJet_area;
   Bool_t          PuppiJet_available;
   vector<float>   *PuppiJet_chEmEF;
   vector<float>   *PuppiJet_chHEF;
   vector<float>   *PuppiJet_chHM;
   vector<vector<unsigned int> > *PuppiJet_drRhIds;
   vector<float>   *PuppiJet_energy;
   vector<float>   *PuppiJet_eta;
   vector<float>   *PuppiJet_genJetLlpDr;
   vector<float>   *PuppiJet_genDptMatch;
   vector<float>   *PuppiJet_genDrMatch;
   vector<float>   *PuppiJet_genEnergy;
   vector<float>   *PuppiJet_genEta;
   vector<float>   *PuppiJet_genImpactAngle;
   vector<int>     *PuppiJet_genJetIdx;
   vector<int>     *PuppiJet_genJetLlpId;
   vector<float>   *PuppiJet_genJetLlpRp;
   vector<float>   *PuppiJet_genPhi;
   vector<float>   *PuppiJet_genPt;
   vector<float>   *PuppiJet_genQrkLlpDr;
   vector<int>     *PuppiJet_genQrkLlpId;
   vector<float>   *PuppiJet_genQrkLlpRp;
   vector<float>   *PuppiJet_genTOF;
   vector<float>   *PuppiJet_genTime;
   vector<float>   *PuppiJet_genTimeLLP;
   vector<int>     *PuppiJet_idLoose;
   vector<int>     *PuppiJet_idTight;
   vector<int>     *PuppiJet_idTightLepVeto;
   vector<bool>    *PuppiJet_passLegacyCoverage;
   vector<float>   *PuppiJet_mass;
   vector<float>   *PuppiJet_muEF;
   vector<float>   *PuppiJet_muonSubtrDeltaEta;
   vector<float>   *PuppiJet_muonSubtrDeltaPhi;
   vector<float>   *PuppiJet_muonSubtrFactor;
   vector<float>   *PuppiJet_muonSubtrRawEta;
   vector<float>   *PuppiJet_muonSubtrRawPhi;
   vector<float>   *PuppiJet_muonSubtrRawPt;
   vector<float>   *PuppiJet_neEmEF;
   vector<float>   *PuppiJet_neHEF;
   vector<float>   *PuppiJet_neHM;
   vector<vector<unsigned int> > *PuppiJet_egIndxs;
   vector<float>   *PuppiJet_phi;
   vector<float>   *PuppiJet_pt;
   vector<int>     *PuppiJet_puIdBitmap;
   vector<float>   *PuppiJet_puIdDisc;
   vector<int>     *PuppiJet_puIdLoose;
   vector<int>     *PuppiJet_puIdMedium;
   vector<int>     *PuppiJet_puIdTight;
   vector<float>   *PuppiJet_rawFactor;
   vector<int>     *PuppiJet_nConstituents;
   vector<float>   *Muon_energy;
   vector<float>   *Muon_eta;
   vector<int>     *Muon_genIdx;
   vector<int>     *Muon_genSigWZId;
   vector<int>     *Muon_genSigXMomId;
   vector<bool>    *Muon_isPromptMuon;
   vector<float>   *Muon_phi;
   vector<float>   *Muon_pt;
   vector<float>   *Muon_px;
   vector<float>   *Muon_py;
   vector<float>   *Muon_pz;
   vector<bool>    *Muon_hasGenMatch;
   vector<bool>    *Muon_isGlobalMuon;
   vector<bool>    *Muon_isLWZP;
   vector<bool>    *Muon_isPFMuon;
   vector<bool>    *Muon_isStandAloneMuon;
   vector<bool>    *Muon_isTrackerMuon;
   vector<bool>    *Muon_isLoose;
   vector<bool>    *Muon_isMedium;
   Int_t           Muon_nGenMatch;
   Int_t           Muon_nMuons;
   Int_t           Muon_nPrompt;
   Int_t           Muon_nSelMuons;
   Int_t           Muon_nSVMatched;
   vector<bool>    *Muon_passPrompt;
   vector<bool>    *Muon_hasSVMatch;
   vector<bool>    *Muon_isTight;
   Float_t         Met_CPt;
   Float_t         Met_Cpx;
   Float_t         Met_Cpy;
   Float_t         Met_CsumEt;
   Float_t         Met_phi;
   Float_t         Met_pt;
   Bool_t          Met_puppiRawAvailable;
   Float_t         Met_puppiRawPhi;
   Float_t         Met_puppiRawPt;
   Float_t         Met_puppiRawSumEt;
   Float_t         Met_px;
   Float_t         Met_py;
   Bool_t          Met_rawAvailable;
   Float_t         Met_rawPhi;
   Float_t         Met_rawPt;
   Float_t         Met_rawSumEt;
   Float_t         Met_sumEt;
   vector<float>   *Photon_ecalRHSumEtConeDR04;
   vector<float>   *Photon_energy;
   vector<float>   *Photon_energyErr;
   vector<float>   *Photon_eta;
   vector<bool>    *Photon_excluded;
   vector<int>     *Photon_genIdx;
   vector<int>     *Photon_genSigXMomId;
   vector<float>   *Photon_hadOverEM;
   vector<float>   *Photon_hadTowOverEM;
   vector<float>   *Photon_hcalTowerSumEtBcConeDR04;
   vector<float>   *Photon_hcalTowerSumEtConeDR04;
   vector<bool>    *Photon_isOot;
   vector<float>   *Photon_nTrkHollowConeDR04;
   vector<float>   *Photon_nTrkSolidConeDR04;
   vector<int>     *Photon_cutBasedLoose;
   vector<int>     *Photon_cutBasedMedium;
   vector<int>     *Photon_cutBasedTight;
   vector<int>     *Photon_mvaID_WP80;
   vector<int>     *Photon_mvaID_WP90;
   vector<float>   *Photon_phi;
   vector<float>   *Photon_pt;
   vector<float>   *Photon_px;
   vector<float>   *Photon_py;
   vector<float>   *Photon_pz;
   vector<float>   *Photon_r9;
   vector<float>   *Photon_s4;
   vector<float>   *Photon_seedTOFTime;
   vector<float>   *Photon_SigmaIEtaIEta;
   vector<float>   *Photon_trkSumPtHollowConeDR03;
   vector<float>   *Photon_trkSumPtHollowConeDR04;
   vector<float>   *Photon_trkSumPtSolidConeDR04;
   vector<float>   *Photon_ecalPFClusterIso;
   vector<bool>    *Photon_electronVeto;
   vector<bool>    *hasConversionTracks;
   vector<bool>    *Photon_pixelSeed;
   vector<float>   *Photon_hcalPFClusterIso;
   vector<float>   *Photon_Hoe_PUcorr;
   Int_t           Photon_nPhoton;
   vector<bool>    *Photon_isSelect;
   vector<float>   *Photon_pfChargedIso;
   vector<float>   *Photon_pfChargedIsoPFPV;
   vector<float>   *Photon_pfChargedIsoWorstVtx;
   vector<float>   *Photon_pfPhoIso03;
   vector<float>   *pfRelIso03_all_quadratic;
   vector<float>   *pfRelIso03_chg_quadratic;
   vector<int>     *Photon_scIndex;
   vector<float>   *Photon_sieie;
   vector<float>   *Photon_sieip;
   vector<float>   *Photon_sipip;
   vector<float>   *Track_absIso;
   vector<int>     *Track_charge;
   vector<float>   *Track_chi2;
   vector<float>   *Track_dxy;
   vector<vector<unsigned int> > *Track_ecalDetIds;
   vector<float>   *Track_eta;
   vector<float>   *Track_etaError;
   vector<vector<unsigned int> > *Track_hcalDetIds;
   vector<float>   *Track_ip2D;
   vector<float>   *Track_ip3D;
   vector<bool>    *Track_isGenTrack;
   vector<float>   *Track_lambda;
   vector<float>   *Track_miniRelIso;
   vector<int>     *Track_pdgId;
   vector<float>   *Track_mrelisolep;
   Int_t           Track_nIsoTracks;
   vector<int>     *Track_nLostHits;
   vector<int>     *Track_nValidHits;
   vector<float>   *Track_ndof;
   vector<float>   *Track_normalizedChi2;
   vector<float>   *Track_p;
   vector<float>   *Track_pathLength;
   vector<float>   *Track_phi;
   vector<float>   *Track_phiError;
   vector<float>   *Track_pt;
   vector<float>   *Track_ptError;
   vector<float>   *Track_px;
   vector<float>   *Track_py;
   vector<float>   *Track_pz;
   vector<float>   *Track_qoverp;
   vector<int>     *Track_qualityMask;
   vector<float>   *Track_relIso;
   vector<float>   *Track_relisolep;
   vector<vector<int> > *Track_scIndexs;
   vector<float>   *Track_sip2D;
   vector<float>   *Track_sip3D;
   vector<float>   *Track_theta;
   vector<float>   *Track_vx;
   vector<float>   *Track_vy;
   vector<float>   *Track_vz;

   // List of branches
   TBranch        *b_GenVertex_dxy;   //!
   TBranch        *b_GenVertex_eta;   //!
   TBranch        *b_GenVertex_isElectron;   //!
   TBranch        *b_GenVertex_isHadronic;   //!
   TBranch        *b_GenVertex_isMuon;   //!
   TBranch        *b_GenVertex_mass;   //!
   TBranch        *b_GenVertex_nElectron;   //!
   TBranch        *b_GenVertex_nHadronic;   //!
   TBranch        *b_GenVertex_nMuon;   //!
   TBranch        *b_GenVertex_nTotal;   //!
   TBranch        *b_GenVertex_nTracks;   //!
   TBranch        *b_GenVertex_p;   //!
   TBranch        *b_GenVertex_passSelection;   //!
   TBranch        *b_GenVertex_passSelectionAndCuts;   //!
   TBranch        *b_GenVertex_phi;   //!
   TBranch        *b_GenVertex_pt;   //!
   TBranch        *b_GenVertex_px;   //!
   TBranch        *b_GenVertex_py;   //!
   TBranch        *b_GenVertex_pz;   //!
   TBranch        *b_GenVertex_x;   //!
   TBranch        *b_GenVertex_y;   //!
   TBranch        *b_GenVertex_z;   //!
   TBranch        *b_VertexTrack_SCDR;   //!
   TBranch        *b_VertexTrack_energySC;   //!
   TBranch        *b_VertexTrack_isSignalElectron;   //!
   TBranch        *b_VertexTrack_isSignalMuon;   //!
   TBranch        *b_VertexTrack_isSignalTrack;   //!
   TBranch        *b_VertexTrack_pathLength;   //!
   TBranch        *b_VertexTrack_ratioPToEnergySC;   //!
   TBranch        *b_VertexTrack_shift3DAfterTrackRemoval;   //!
   TBranch        *b_VertexTrack_shiftDzAfterTrackRemoval;   //!
   TBranch        *b_VertexTrack_trackCompatibility;   //!
   TBranch        *b_VertexTrack_trackCosTheta;   //!
   TBranch        *b_VertexTrack_trackCosThetaAtCM;   //!
   TBranch        *b_VertexTrack_trackIndex;   //!
   TBranch        *b_VertexTrack_vertexIndex;   //!
   TBranch        *b_Vertex_chi2;   //!
   TBranch        *b_Vertex_cosTheta;   //!
   TBranch        *b_Vertex_cxx;   //!
   TBranch        *b_Vertex_cxy;   //!
   TBranch        *b_Vertex_cxz;   //!
   TBranch        *b_Vertex_cyy;   //!
   TBranch        *b_Vertex_cyz;   //!
   TBranch        *b_Vertex_czz;   //!
   TBranch        *b_Vertex_decayAngle;   //!
   TBranch        *b_Vertex_dxy;   //!
   TBranch        *b_Vertex_dxyError;   //!
   TBranch        *b_Vertex_eta;   //!
   TBranch        *b_Vertex_genVertexIndex;   //!
   TBranch        *b_Vertex_isBronze;   //!
   TBranch        *b_Vertex_isGold;   //!
   TBranch        *b_Vertex_isSilver;   //!
   TBranch        *b_Vertex_isUnique;   //!
   TBranch        *b_Vertex_mass;   //!
   TBranch        *b_Vertex_matchRatio;   //!
   TBranch        *b_Vertex_min3D;   //!
   TBranch        *b_Vertex_nTotal;   //!
   TBranch        *b_Vertex_nTracks;   //!
   TBranch        *b_Vertex_ndof;   //!
   TBranch        *b_Vertex_nearestGenVertexIndex;   //!
   TBranch        *b_Vertex_normalizedChi2;   //!
   TBranch        *b_Vertex_p;   //!
   TBranch        *b_Vertex_passLooseElectronID;   //!
   TBranch        *b_Vertex_passLooseID;   //!
   TBranch        *b_Vertex_passLooseMuonID;   //!
   TBranch        *b_Vertex_phi;   //!
   TBranch        *b_Vertex_pt;   //!
   TBranch        *b_Vertex_px;   //!
   TBranch        *b_Vertex_py;   //!
   TBranch        *b_Vertex_pz;   //!
   TBranch        *b_Vertex_scMatchRatio;   //!
   TBranch        *b_Vertex_sumCharge;   //!
   TBranch        *b_Vertex_time;   //!
   TBranch        *b_Vertex_x;   //!
   TBranch        *b_Vertex_y;   //!
   TBranch        *b_Vertex_z;   //!
   TBranch        *b_ECALRecHit_energy;   //!
   TBranch        *b_ECALRecHit_ID;   //!
   TBranch        *b_ECALRecHit_swCross;   //!
   TBranch        *b_ECALRecHit_0TOF;   //!
   TBranch        *b_ECALRecHit_pvTOF;   //!
   TBranch        *b_ECALRecHit_time;   //!
   TBranch        *b_ECALRecHit_timeError;   //!
   TBranch        *b_ECALRecHit_UnCorrTime;   //!
   TBranch        *b_ECALRecHit_amplitude;   //!
   TBranch        *b_ECALRecHit_ampres;   //!
   TBranch        *b_BeamSpot_X;   //!
   TBranch        *b_BeamSpot_Y;   //!
   TBranch        *b_BeamSpot_Z;   //!
   TBranch        *b_ECALRecHit_bsx;   //!
   TBranch        *b_ECALRecHit_bsy;   //!
   TBranch        *b_ECALRecHit_bsz;   //!
   TBranch        *b_ECALRecHit_eta;   //!
   TBranch        *b_ECALRecHit_hasGS1;   //!
   TBranch        *b_ECALRecHit_hasGS6;   //!
   TBranch        *b_ECALRecHit_isDead;   //!
   TBranch        *b_ECALRecHit_isDiWrd;   //!
   TBranch        *b_ECALRecHit_isOOT;   //!
   TBranch        *b_ECALRecHit_isOther;   //!
   TBranch        *b_ECALRecHit_isPoor;   //!
   TBranch        *b_ECALRecHit_isRecov;   //!
   TBranch        *b_ECALRecHit_isTimeValid;   //!
   TBranch        *b_ECALRecHit_isWrd;   //!
   TBranch        *b_ECALRecHit_phi;   //!
   TBranch        *b_ECALRecHit_precentUsed;   //!
   TBranch        *b_ECALRecHit_rhx;   //!
   TBranch        *b_ECALRecHit_rhy;   //!
   TBranch        *b_ECALRecHit_rhz;   //!
   TBranch        *b_SuperCluster_covEtaEta;   //!
   TBranch        *b_SuperCluster_covEtaPhi;   //!
   TBranch        *b_SuperCluster_covPhiPhi;   //!
   TBranch        *b_SuperCluster_energyRaw;   //!
   TBranch        *b_SuperCluster_etaWidth;   //!
   TBranch        *b_SuperCluster_excluded;   //!
   TBranch        *b_SuperCluster_seedIsEB;   //!
   TBranch        *b_SuperCluster_isScEtaEB;   //!
   TBranch        *b_SuperCluster_isScEtaEE;   //!
   TBranch        *b_SuperCluster_isOot;   //!
   TBranch        *b_SuperCluster_original;   //!
   TBranch        *b_SuperCluster_phiWidth;   //!
   TBranch        *b_SuperCluster_salp;   //!
   TBranch        *b_SuperCluster_smaj;   //!
   TBranch        *b_SuperCluster_smin;   //!
   TBranch        *b_SuperCluster_seediEtaOriX;   //!
   TBranch        *b_SuperCluster_seediPhiOriY;   //!
   TBranch        *b_SuperCluster_nBasicClusters;   //!
   TBranch        *b_SuperCluster_ElectronIndx;   //!
   TBranch        *b_SuperCluster_energy;   //!
   TBranch        *b_SuperCluster_eta;   //!
   TBranch        *b_SuperCluster_clcx;   //!
   TBranch        *b_SuperCluster_clcy;   //!
   TBranch        *b_SuperCluster_clcz;   //!
   TBranch        *b_SuperCluster_nSuperCluster;   //!
   TBranch        *b_SuperCluster_nRHXtals;   //!
   TBranch        *b_SuperCluster_ObjectPdgId;   //!
   TBranch        *b_SuperCluster_phi;   //!
   TBranch        *b_SuperCluster_PhotonIndx;   //!
   TBranch        *b_SuperCluster_rhFracs;   //!
   TBranch        *b_SuperCluster_rhIds;   //!
   TBranch        *b_SuperCluster_XtalSeedID;   //!
   TBranch        *b_SuperCluster_nHFXtals;   //!
   TBranch        *b_SuperCluster_SeedTime;   //!
   TBranch        *b_SuperCluster_TrackIndx;   //!
   TBranch        *b_SuperCluster_x_calo;   //!
   TBranch        *b_SuperCluster_y_calo;   //!
   TBranch        *b_SuperCluster_z_calo;   //!
   TBranch        *b_Electron_DetaSCTV;   //!
   TBranch        *b_Electron_DphiSCTV;   //!
   TBranch        *b_Electron_energy;   //!
   TBranch        *b_Electron_eta;   //!
   TBranch        *b_Electron_genIdx;   //!
   TBranch        *b_Electron_genSigWZId;   //!
   TBranch        *b_Electron_genSigXMomId;   //!
   TBranch        *b_Electron_HOE;   //!
   TBranch        *b_Electron_isLVeto;   //!
   TBranch        *b_Electron_isLoose;   //!
   TBranch        *b_Electron_isMedium;   //!
   TBranch        *b_Electron_isPrompt;   //!
   TBranch        *b_Electron_isVeto;   //!
   TBranch        *b_Electron_phi;   //!
   TBranch        *b_Electron_pt;   //!
   TBranch        *b_Electron_px;   //!
   TBranch        *b_Electron_py;   //!
   TBranch        *b_Electron_pz;   //!
   TBranch        *b_Electron_seedTOFTime;   //!
   TBranch        *b_Electron_Sieie;   //!
   TBranch        *b_Electron_trackz;   //!
   TBranch        *b_Electron_Vdetaseed;   //!
   TBranch        *b_Electron_Vdpscvc;   //!
   TBranch        *b_Electron_Vhoec;   //!
   TBranch        *b_Electron_Vmistrack;   //!
   TBranch        *b_Electron_Vooemoop;   //!
   TBranch        *b_Electron_VrelIsoWithEA;   //!
   TBranch        *b_Electron_Vsieiec;   //!
   TBranch        *b_Electron_hasGenMatch;   //!
   TBranch        *b_Electron_isLWZP;   //!
   TBranch        *b_Electron_nElectrons;   //!
   TBranch        *b_Electron_nGenMatch;   //!
   TBranch        *b_Electron_nPrompt;   //!
   TBranch        *b_Electron_nSVMatched;   //!
   TBranch        *b_Electron_nSelElectrons;   //!
   TBranch        *b_Electron_passConversionVeto;   //!
   TBranch        *b_Electron_passPrompt;   //!
   TBranch        *b_Electron_scIndex;   //!
   TBranch        *b_Electron_hasSVMatch;   //!
   TBranch        *b_Flag_BadChargedCandidateFilter;   //!
   TBranch        *b_Flag_BadChargedCandidateSummer16Filter;   //!
   TBranch        *b_Flag_BadPFMuonDzFilter;   //!
   TBranch        *b_Flag_BadPFMuonFilter;   //!
   TBranch        *b_Flag_BadPFMuonSummer16Filter;   //!
   TBranch        *b_Flag_CSCTightHalo2015Filter;   //!
   TBranch        *b_Flag_CSCTightHaloFilter;   //!
   TBranch        *b_Flag_CSCTightHaloTrkMuUnvetoFilter;   //!
   TBranch        *b_Flag_EcalDeadCellBoundaryEnergyFilter;   //!
   TBranch        *b_Flag_EcalDeadCellTriggerPrimitiveFilter;   //!
   TBranch        *b_Flag_HBHENoiseFilter;   //!
   TBranch        *b_Flag_HBHENoiseIsoFilter;   //!
   TBranch        *b_Flag_HcalStripHaloFilter;   //!
   TBranch        *b_Flag_METFilters;   //!
   TBranch        *b_Flag_chargedHadronTrackResolutionFilter;   //!
   TBranch        *b_Flag_ecalBadCalibFilter;   //!
   TBranch        *b_Flag_ecalLaserCorrFilter;   //!
   TBranch        *b_Flag_eeBadScFilter;   //!
   TBranch        *b_Flag_globalSuperTightHalo2016Filter;   //!
   TBranch        *b_Flag_globalTightHalo2016Filter;   //!
   TBranch        *b_Flag_goodVertices;   //!
   TBranch        *b_Flag_hcalLaserEventFilter;   //!
   TBranch        *b_Flag_hfNoisyHitsFilter;   //!
   TBranch        *b_Flag_muonBadTrackFilter;   //!
   TBranch        *b_Flag_trkPOGFilters;   //!
   TBranch        *b_Flag_trkPOG_logErrorTooManyClusters;   //!
   TBranch        *b_Flag_trkPOG_manystripclus53X;   //!
   TBranch        *b_Flag_trkPOG_toomanystripclus53X;   //!
   TBranch        *b_HLT_PFMET100_PFMHT100_IDTight_v;   //!
   TBranch        *b_HLT_PFMET120_PFMHT120_IDTight_PFHT60_v;   //!
   TBranch        *b_HLT_PFMET120_PFMHT120_IDTight_v;   //!
   TBranch        *b_HLT_PFMET130_PFMHT130_IDTight_v;   //!
   TBranch        *b_HLT_PFMET140_PFMHT140_IDTight_v;   //!
   TBranch        *b_HLT_PFMET90_PFMHT90_IDTight_v;   //!
   TBranch        *b_HLT_PFMETNoMu100_PFMHTNoMu100_IDTight_v;   //!
   TBranch        *b_HLT_PFMETNoMu120_PFMHTNoMu120_IDTight_PFHT60_v;   //!
   TBranch        *b_HLT_PFMETNoMu120_PFMHTNoMu120_IDTight_v;   //!
   TBranch        *b_HLT_PFMETNoMu130_PFMHTNoMu130_IDTight_v;   //!
   TBranch        *b_HLT_PFMETNoMu140_PFMHTNoMu140_IDTight_v;   //!
   TBranch        *b_HLT_PFMETNoMu90_PFMHTNoMu90_IDTight_v;   //!
   TBranch        *b_HLT_Photon20_v;   //!
   TBranch        *b_Evt_luminosityBlock;   //!
   TBranch        *b_Evt_run;   //!
   TBranch        *b_Evt_event;   //!
   TBranch        *b_Evt_fixedGridRhoAll;   //!
   TBranch        *b_Evt_fixedGridRhoFastjetAll;   //!
   TBranch        *b_Evt_fixedGridRhoFastjetAllCalo;   //!
   TBranch        *b_Evt_fixedGridRhoFastjetAllTmp;   //!
   TBranch        *b_Evt_fixedGridRhoFastjetCentral;   //!
   TBranch        *b_Evt_fixedGridRhoFastjetCentralCalo;   //!
   TBranch        *b_Evt_fixedGridRhoFastjetCentralChargedPileUp;   //!
   TBranch        *b_Evt_fixedGridRhoFastjetCentralNeutral;   //!
   TBranch        *b_PV_npvs;   //!
   TBranch        *b_PV_x;   //!
   TBranch        *b_PV_y;   //!
   TBranch        *b_PV_z;   //!
   TBranch        *b_GenJet_energy;   //!
   TBranch        *b_GenJet_eta;   //!
   TBranch        *b_GenJet_mass;   //!
   TBranch        *b_GenJet_phi;   //!
   TBranch        *b_GenJet_pt;   //!
   TBranch        *b_Xa_energy;   //!
   TBranch        *b_Xa_eta;   //!
   TBranch        *b_Xa_mass;   //!
   TBranch        *b_Xa_Displacment;   //!
   TBranch        *b_Xa_p;   //!
   TBranch        *b_Xa_pdgId;   //!
   TBranch        *b_Xa_phi;   //!
   TBranch        *b_Xa_pt;   //!
   TBranch        *b_Xa_vx;   //!
   TBranch        *b_Xa_vy;   //!
   TBranch        *b_Xa_vz;   //!
   TBranch        *b_Xa_beta;   //!
   TBranch        *b_Xa_ctau;   //!
   TBranch        *b_Xb_energy;   //!
   TBranch        *b_Xb_eta;   //!
   TBranch        *b_Xb_mass;   //!
   TBranch        *b_Xb_Displacment;   //!
   TBranch        *b_Xb_p;   //!
   TBranch        *b_Xb_pdgId;   //!
   TBranch        *b_Xb_phi;   //!
   TBranch        *b_Xb_pt;   //!
   TBranch        *b_Xb_vx;   //!
   TBranch        *b_Xb_vy;   //!
   TBranch        *b_Xb_vz;   //!
   TBranch        *b_Xb_beta;   //!
   TBranch        *b_Xb_ctau;   //!
   TBranch        *b_Evt_fsType;   //!
   TBranch        *b_Gen_charge;   //!
   TBranch        *b_Gen_energy;   //!
   TBranch        *b_Gen_eta;   //!
   TBranch        *b_Gen_GMomPdgId;   //!
   TBranch        *b_Gen_isLWZQ;   //!
   TBranch        *b_Gen_isLWZX;   //!
   TBranch        *b_Gen_mass;   //!
   TBranch        *b_Gen_matchDe;   //!
   TBranch        *b_Gen_matchDr;   //!
   TBranch        *b_Gen_momDisplacment;   //!
   TBranch        *b_Gen_MomEnergy;   //!
   TBranch        *b_Gen_motherIdx;   //!
   TBranch        *b_Gen_MomPdgId;   //!
   TBranch        *b_Gen_MomPx;   //!
   TBranch        *b_Gen_MomPy;   //!
   TBranch        *b_Gen_MomPz;   //!
   TBranch        *b_Gen_MomVx;   //!
   TBranch        *b_Gen_MomVy;   //!
   TBranch        *b_Gen_MomVz;   //!
   TBranch        *b_Gen_nTotal;   //!
   TBranch        *b_Gen_pdgId;   //!
   TBranch        *b_Gen_phi;   //!
   TBranch        *b_Gen_pt;   //!
   TBranch        *b_Gen_px;   //!
   TBranch        *b_Gen_py;   //!
   TBranch        *b_Gen_pz;   //!
   TBranch        *b_Gen_status;   //!
   TBranch        *b_Gen_susEvtType;   //!
   TBranch        *b_Gen_susId;   //!
   TBranch        *b_Gen_vx;   //!
   TBranch        *b_Gen_vy;   //!
   TBranch        *b_Gen_vz;   //!
   TBranch        *b_Evt_genWgt;   //!
   TBranch        *b_Evt_hasLWZQ;   //!
   TBranch        *b_Evt_hasLWZX;   //!
   TBranch        *b_Evt_isGG;   //!
   TBranch        *b_Evt_isGH;   //!
   TBranch        *b_Evt_isGZ;   //!
   TBranch        *b_Evt_isHH;   //!
   TBranch        *b_Evt_isZH;   //!
   TBranch        *b_Evt_isZZ;   //!
   TBranch        *b_Evt_nLWZX;   //!
   TBranch        *b_Evt_nValidXs;   //!
   TBranch        *b_Evt_nXs;   //!
   TBranch        *b_Jet_area;   //!
   TBranch        *b_Jet_chEmEF;   //!
   TBranch        *b_Jet_chHEF;   //!
   TBranch        *b_Jet_chHM;   //!
   TBranch        *b_Jet_drRhIds;   //!
   TBranch        *b_Jet_energy;   //!
   TBranch        *b_Jet_eta;   //!
   TBranch        *b_Jet_genJetLlpDr;   //!
   TBranch        *b_Jet_genDptMatch;   //!
   TBranch        *b_Jet_genDrMatch;   //!
   TBranch        *b_Jet_genEnergy;   //!
   TBranch        *b_Jet_genEta;   //!
   TBranch        *b_Jet_genImpactAngle;   //!
   TBranch        *b_Jet_genJetIdx;   //!
   TBranch        *b_Jet_genJetLlpId;   //!
   TBranch        *b_Jet_genJetLlpRp;   //!
   TBranch        *b_Jet_genPhi;   //!
   TBranch        *b_Jet_genPt;   //!
   TBranch        *b_Jet_genQrkLlpDr;   //!
   TBranch        *b_Jet_genQrkLlpId;   //!
   TBranch        *b_Jet_genQrkLlpRp;   //!
   TBranch        *b_Jet_genTOF;   //!
   TBranch        *b_Jet_genTime;   //!
   TBranch        *b_Jet_genTimeLLP;   //!
   TBranch        *b_Jet_idLoose;   //!
   TBranch        *b_Jet_idTight;   //!
   TBranch        *b_Jet_idTightLepVeto;   //!
   TBranch        *b_Jet_passLegacyCoverage;   //!
   TBranch        *b_Jet_mass;   //!
   TBranch        *b_Jet_muEF;   //!
   TBranch        *b_Jet_muonSubtrDeltaEta;   //!
   TBranch        *b_Jet_muonSubtrDeltaPhi;   //!
   TBranch        *b_Jet_muonSubtrFactor;   //!
   TBranch        *b_Jet_muonSubtrRawEta;   //!
   TBranch        *b_Jet_muonSubtrRawPhi;   //!
   TBranch        *b_Jet_muonSubtrRawPt;   //!
   TBranch        *b_Jet_neEmEF;   //!
   TBranch        *b_Jet_neHEF;   //!
   TBranch        *b_Jet_neHM;   //!
   TBranch        *b_Jet_egIndxs;   //!
   TBranch        *b_Jet_phi;   //!
   TBranch        *b_Jet_pt;   //!
   TBranch        *b_Jet_puIdDisc;   //!
   TBranch        *b_Jet_puIdLoose;   //!
   TBranch        *b_Jet_puIdMedium;   //!
   TBranch        *b_Jet_puIdTight;   //!
   TBranch        *b_Jet_rawFactor;   //!
   TBranch        *b_Jet_nConstituents;   //!
   TBranch        *b_PuppiJet_area;   //!
   TBranch        *b_PuppiJet_available;   //!
   TBranch        *b_PuppiJet_chEmEF;   //!
   TBranch        *b_PuppiJet_chHEF;   //!
   TBranch        *b_PuppiJet_chHM;   //!
   TBranch        *b_PuppiJet_drRhIds;   //!
   TBranch        *b_PuppiJet_energy;   //!
   TBranch        *b_PuppiJet_eta;   //!
   TBranch        *b_PuppiJet_genJetLlpDr;   //!
   TBranch        *b_PuppiJet_genDptMatch;   //!
   TBranch        *b_PuppiJet_genDrMatch;   //!
   TBranch        *b_PuppiJet_genEnergy;   //!
   TBranch        *b_PuppiJet_genEta;   //!
   TBranch        *b_PuppiJet_genImpactAngle;   //!
   TBranch        *b_PuppiJet_genJetIdx;   //!
   TBranch        *b_PuppiJet_genJetLlpId;   //!
   TBranch        *b_PuppiJet_genJetLlpRp;   //!
   TBranch        *b_PuppiJet_genPhi;   //!
   TBranch        *b_PuppiJet_genPt;   //!
   TBranch        *b_PuppiJet_genQrkLlpDr;   //!
   TBranch        *b_PuppiJet_genQrkLlpId;   //!
   TBranch        *b_PuppiJet_genQrkLlpRp;   //!
   TBranch        *b_PuppiJet_genTOF;   //!
   TBranch        *b_PuppiJet_genTime;   //!
   TBranch        *b_PuppiJet_genTimeLLP;   //!
   TBranch        *b_PuppiJet_idLoose;   //!
   TBranch        *b_PuppiJet_idTight;   //!
   TBranch        *b_PuppiJet_idTightLepVeto;   //!
   TBranch        *b_PuppiJet_passLegacyCoverage;   //!
   TBranch        *b_PuppiJet_mass;   //!
   TBranch        *b_PuppiJet_muEF;   //!
   TBranch        *b_PuppiJet_muonSubtrDeltaEta;   //!
   TBranch        *b_PuppiJet_muonSubtrDeltaPhi;   //!
   TBranch        *b_PuppiJet_muonSubtrFactor;   //!
   TBranch        *b_PuppiJet_muonSubtrRawEta;   //!
   TBranch        *b_PuppiJet_muonSubtrRawPhi;   //!
   TBranch        *b_PuppiJet_muonSubtrRawPt;   //!
   TBranch        *b_PuppiJet_neEmEF;   //!
   TBranch        *b_PuppiJet_neHEF;   //!
   TBranch        *b_PuppiJet_neHM;   //!
   TBranch        *b_PuppiJet_egIndxs;   //!
   TBranch        *b_PuppiJet_phi;   //!
   TBranch        *b_PuppiJet_pt;   //!
   TBranch        *b_PuppiJet_puIdBitmap;   //!
   TBranch        *b_PuppiJet_puIdDisc;   //!
   TBranch        *b_PuppiJet_puIdLoose;   //!
   TBranch        *b_PuppiJet_puIdMedium;   //!
   TBranch        *b_PuppiJet_puIdTight;   //!
   TBranch        *b_PuppiJet_rawFactor;   //!
   TBranch        *b_PuppiJet_nConstituents;   //!
   TBranch        *b_Muon_energy;   //!
   TBranch        *b_Muon_eta;   //!
   TBranch        *b_Muon_genIdx;   //!
   TBranch        *b_Muon_genSigWZId;   //!
   TBranch        *b_Muon_genSigXMomId;   //!
   TBranch        *b_Muon_isPromptMuon;   //!
   TBranch        *b_Muon_phi;   //!
   TBranch        *b_Muon_pt;   //!
   TBranch        *b_Muon_px;   //!
   TBranch        *b_Muon_py;   //!
   TBranch        *b_Muon_pz;   //!
   TBranch        *b_Muon_hasGenMatch;   //!
   TBranch        *b_Muon_isGlobalMuon;   //!
   TBranch        *b_Muon_isLWZP;   //!
   TBranch        *b_Muon_isPFMuon;   //!
   TBranch        *b_Muon_isStandAloneMuon;   //!
   TBranch        *b_Muon_isTrackerMuon;   //!
   TBranch        *b_Muon_isLoose;   //!
   TBranch        *b_Muon_isMedium;   //!
   TBranch        *b_Muon_nGenMatch;   //!
   TBranch        *b_Muon_nMuons;   //!
   TBranch        *b_Muon_nPrompt;   //!
   TBranch        *b_Muon_nSelMuons;   //!
   TBranch        *b_Muon_nSVMatched;   //!
   TBranch        *b_Muon_passPrompt;   //!
   TBranch        *b_Muon_hasSVMatch;   //!
   TBranch        *b_Muon_isTight;   //!
   TBranch        *b_Met_CPt;   //!
   TBranch        *b_Met_Cpx;   //!
   TBranch        *b_Met_Cpy;   //!
   TBranch        *b_Met_CsumEt;   //!
   TBranch        *b_Met_phi;   //!
   TBranch        *b_Met_pt;   //!
   TBranch        *b_Met_puppiRawAvailable;   //!
   TBranch        *b_Met_puppiRawPhi;   //!
   TBranch        *b_Met_puppiRawPt;   //!
   TBranch        *b_Met_puppiRawSumEt;   //!
   TBranch        *b_Met_px;   //!
   TBranch        *b_Met_py;   //!
   TBranch        *b_Met_rawAvailable;   //!
   TBranch        *b_Met_rawPhi;   //!
   TBranch        *b_Met_rawPt;   //!
   TBranch        *b_Met_rawSumEt;   //!
   TBranch        *b_Met_sumEt;   //!
   TBranch        *b_Photon_ecalRHSumEtConeDR04;   //!
   TBranch        *b_Photon_energy;   //!
   TBranch        *b_Photon_energyErr;   //!
   TBranch        *b_Photon_eta;   //!
   TBranch        *b_Photon_excluded;   //!
   TBranch        *b_Photon_genIdx;   //!
   TBranch        *b_Photon_genSigXMomId;   //!
   TBranch        *b_Photon_hadOverEM;   //!
   TBranch        *b_Photon_hadTowOverEM;   //!
   TBranch        *b_Photon_hcalTowerSumEtBcConeDR04;   //!
   TBranch        *b_Photon_hcalTowerSumEtConeDR04;   //!
   TBranch        *b_Photon_isOot;   //!
   TBranch        *b_Photon_nTrkHollowConeDR04;   //!
   TBranch        *b_Photon_nTrkSolidConeDR04;   //!
   TBranch        *b_Photon_cutBasedLoose;   //!
   TBranch        *b_Photon_cutBasedMedium;   //!
   TBranch        *b_Photon_cutBasedTight;   //!
   TBranch        *b_Photon_mvaID_WP80;   //!
   TBranch        *b_Photon_mvaID_WP90;   //!
   TBranch        *b_Photon_phi;   //!
   TBranch        *b_Photon_pt;   //!
   TBranch        *b_Photon_px;   //!
   TBranch        *b_Photon_py;   //!
   TBranch        *b_Photon_pz;   //!
   TBranch        *b_Photon_r9;   //!
   TBranch        *b_Photon_s4;   //!
   TBranch        *b_Photon_seedTOFTime;   //!
   TBranch        *b_Photon_SigmaIEtaIEta;   //!
   TBranch        *b_Photon_trkSumPtHollowConeDR03;   //!
   TBranch        *b_Photon_trkSumPtHollowConeDR04;   //!
   TBranch        *b_Photon_trkSumPtSolidConeDR04;   //!
   TBranch        *b_Photon_ecalPFClusterIso;   //!
   TBranch        *b_Photon_electronVeto;   //!
   TBranch        *b_hasConversionTracks;   //!
   TBranch        *b_Photon_pixelSeed;   //!
   TBranch        *b_Photon_hcalPFClusterIso;   //!
   TBranch        *b_Photon_Hoe_PUcorr;   //!
   TBranch        *b_Photon_nPhoton;   //!
   TBranch        *b_Photon_isSelect;   //!
   TBranch        *b_Photon_pfChargedIso;   //!
   TBranch        *b_Photon_pfChargedIsoPFPV;   //!
   TBranch        *b_Photon_pfChargedIsoWorstVtx;   //!
   TBranch        *b_Photon_pfPhoIso03;   //!
   TBranch        *b_pfRelIso03_all_quadratic;   //!
   TBranch        *b_pfRelIso03_chg_quadratic;   //!
   TBranch        *b_Photon_scIndex;   //!
   TBranch        *b_Photon_sieie;   //!
   TBranch        *b_Photon_sieip;   //!
   TBranch        *b_Photon_sipip;   //!
   TBranch        *b_Track_absIso;   //!
   TBranch        *b_Track_charge;   //!
   TBranch        *b_Track_chi2;   //!
   TBranch        *b_Track_dxy;   //!
   TBranch        *b_Track_ecalDetIds;   //!
   TBranch        *b_Track_eta;   //!
   TBranch        *b_Track_etaError;   //!
   TBranch        *b_Track_hcalDetIds;   //!
   TBranch        *b_Track_ip2D;   //!
   TBranch        *b_Track_ip3D;   //!
   TBranch        *b_Track_isGenTrack;   //!
   TBranch        *b_Track_lambda;   //!
   TBranch        *b_Track_miniRelIso;   //!
   TBranch        *b_Track_pdgId;   //!
   TBranch        *b_Track_mrelisolep;   //!
   TBranch        *b_Track_nIsoTracks;   //!
   TBranch        *b_Track_nLostHits;   //!
   TBranch        *b_Track_nValidHits;   //!
   TBranch        *b_Track_ndof;   //!
   TBranch        *b_Track_normalizedChi2;   //!
   TBranch        *b_Track_p;   //!
   TBranch        *b_Track_pathLength;   //!
   TBranch        *b_Track_phi;   //!
   TBranch        *b_Track_phiError;   //!
   TBranch        *b_Track_pt;   //!
   TBranch        *b_Track_ptError;   //!
   TBranch        *b_Track_px;   //!
   TBranch        *b_Track_py;   //!
   TBranch        *b_Track_pz;   //!
   TBranch        *b_Track_qoverp;   //!
   TBranch        *b_Track_qualityMask;   //!
   TBranch        *b_Track_relIso;   //!
   TBranch        *b_Track_relisolep;   //!
   TBranch        *b_Track_scIndexs;   //!
   TBranch        *b_Track_sip2D;   //!
   TBranch        *b_Track_sip3D;   //!
   TBranch        *b_Track_theta;   //!
   TBranch        *b_Track_vx;   //!
   TBranch        *b_Track_vy;   //!
   TBranch        *b_Track_vz;   //!

   LoopingInterfaceSMS(TTree *tree=0);
   virtual ~LoopingInterfaceSMS();
   virtual Int_t    Cut(Long64_t entry);
   virtual Int_t    GetEntry(Long64_t entry);
   virtual Long64_t LoadTree(Long64_t entry);
   virtual void     Init(TTree *tree);
   virtual void     Loop();
   virtual Bool_t   Notify();
   virtual void     Show(Long64_t entry = -1);
};

#endif

#ifdef LoopingInterfaceSMS_cxx
LoopingInterfaceSMS::LoopingInterfaceSMS(TTree *tree) : fChain(0) 
{
// if parameter tree is not specified (or zero), connect the file
// used to generate this class and read the Tree.
   if (tree == 0) {
      TFile *f = (TFile*)gROOT->GetListOfFiles()->FindObject("../SMS_2300_1300_1000_0p5/merged.root");
      if (!f || !f->IsOpen()) {
         f = new TFile("../SMS_2300_1300_1000_0p5/merged.root");
      }
      TDirectory * dir = (TDirectory*)f->Get("../SMS_2300_1300_1000_0p5/merged.root:/tree");
      dir->GetObject("llpgtree",tree);

   }
   Init(tree);
}

LoopingInterfaceSMS::~LoopingInterfaceSMS()
{
   if (!fChain) return;
   delete fChain->GetCurrentFile();
}

Int_t LoopingInterfaceSMS::GetEntry(Long64_t entry)
{
// Read contents of entry.
   if (!fChain) return 0;
   return fChain->GetEntry(entry);
}
Long64_t LoopingInterfaceSMS::LoadTree(Long64_t entry)
{
// Set the environment to read one entry
   if (!fChain) return -5;
   Long64_t centry = fChain->LoadTree(entry);
   if (centry < 0) return centry;
   if (fChain->GetTreeNumber() != fCurrent) {
      fCurrent = fChain->GetTreeNumber();
      Notify();
   }
   return centry;
}

void LoopingInterfaceSMS::Init(TTree *tree)
{
   // The Init() function is called when the selector needs to initialize
   // a new tree or chain. Typically here the branch addresses and branch
   // pointers of the tree will be set.
   // It is normally not necessary to make changes to the generated
   // code, but the routine can be extended by the user if needed.
   // Init() will be called many times when running on PROOF
   // (once per file to be processed).

   // Set object pointer
   GenVertex_dxy = 0;
   GenVertex_eta = 0;
   GenVertex_isElectron = 0;
   GenVertex_isHadronic = 0;
   GenVertex_isMuon = 0;
   GenVertex_mass = 0;
   GenVertex_nTracks = 0;
   GenVertex_p = 0;
   GenVertex_passSelection = 0;
   GenVertex_passSelectionAndCuts = 0;
   GenVertex_phi = 0;
   GenVertex_pt = 0;
   GenVertex_px = 0;
   GenVertex_py = 0;
   GenVertex_pz = 0;
   GenVertex_x = 0;
   GenVertex_y = 0;
   GenVertex_z = 0;
   VertexTrack_SCDR = 0;
   VertexTrack_energySC = 0;
   VertexTrack_isSignalElectron = 0;
   VertexTrack_isSignalMuon = 0;
   VertexTrack_isSignalTrack = 0;
   VertexTrack_pathLength = 0;
   VertexTrack_ratioPToEnergySC = 0;
   VertexTrack_shift3DAfterTrackRemoval = 0;
   VertexTrack_shiftDzAfterTrackRemoval = 0;
   VertexTrack_trackCompatibility = 0;
   VertexTrack_trackCosTheta = 0;
   VertexTrack_trackCosThetaAtCM = 0;
   VertexTrack_trackIndex = 0;
   VertexTrack_vertexIndex = 0;
   Vertex_chi2 = 0;
   Vertex_cosTheta = 0;
   Vertex_cxx = 0;
   Vertex_cxy = 0;
   Vertex_cxz = 0;
   Vertex_cyy = 0;
   Vertex_cyz = 0;
   Vertex_czz = 0;
   Vertex_decayAngle = 0;
   Vertex_dxy = 0;
   Vertex_dxyError = 0;
   Vertex_eta = 0;
   Vertex_genVertexIndex = 0;
   Vertex_isBronze = 0;
   Vertex_isGold = 0;
   Vertex_isSilver = 0;
   Vertex_isUnique = 0;
   Vertex_mass = 0;
   Vertex_matchRatio = 0;
   Vertex_min3D = 0;
   Vertex_nTracks = 0;
   Vertex_ndof = 0;
   Vertex_nearestGenVertexIndex = 0;
   Vertex_normalizedChi2 = 0;
   Vertex_p = 0;
   Vertex_passLooseElectronID = 0;
   Vertex_passLooseID = 0;
   Vertex_passLooseMuonID = 0;
   Vertex_phi = 0;
   Vertex_pt = 0;
   Vertex_px = 0;
   Vertex_py = 0;
   Vertex_pz = 0;
   Vertex_scMatchRatio = 0;
   Vertex_sumCharge = 0;
   Vertex_time = 0;
   Vertex_x = 0;
   Vertex_y = 0;
   Vertex_z = 0;
   ECALRecHit_energy = 0;
   ECALRecHit_ID = 0;
   ECALRecHit_swCross = 0;
   ECALRecHit_0TOF = 0;
   ECALRecHit_pvTOF = 0;
   ECALRecHit_time = 0;
   ECALRecHit_timeError = 0;
   ECALRecHit_UnCorrTime = 0;
   ECALRecHit_amplitude = 0;
   ECALRecHit_ampres = 0;
   BeamSpot_X = 0;
   BeamSpot_Y = 0;
   BeamSpot_Z = 0;
   ECALRecHit_bsx = 0;
   ECALRecHit_bsy = 0;
   ECALRecHit_bsz = 0;
   ECALRecHit_eta = 0;
   ECALRecHit_hasGS1 = 0;
   ECALRecHit_hasGS6 = 0;
   ECALRecHit_isDead = 0;
   ECALRecHit_isDiWrd = 0;
   ECALRecHit_isOOT = 0;
   ECALRecHit_isOther = 0;
   ECALRecHit_isPoor = 0;
   ECALRecHit_isRecov = 0;
   ECALRecHit_isTimeValid = 0;
   ECALRecHit_isWrd = 0;
   ECALRecHit_phi = 0;
   ECALRecHit_precentUsed = 0;
   ECALRecHit_rhx = 0;
   ECALRecHit_rhy = 0;
   ECALRecHit_rhz = 0;
   SuperCluster_covEtaEta = 0;
   SuperCluster_covEtaPhi = 0;
   SuperCluster_covPhiPhi = 0;
   SuperCluster_energyRaw = 0;
   SuperCluster_etaWidth = 0;
   SuperCluster_excluded = 0;
   SuperCluster_seedIsEB = 0;
   SuperCluster_isScEtaEB = 0;
   SuperCluster_isScEtaEE = 0;
   SuperCluster_isOot = 0;
   SuperCluster_original = 0;
   SuperCluster_phiWidth = 0;
   SuperCluster_salp = 0;
   SuperCluster_smaj = 0;
   SuperCluster_smin = 0;
   SuperCluster_seediEtaOriX = 0;
   SuperCluster_seediPhiOriY = 0;
   SuperCluster_nBasicClusters = 0;
   SuperCluster_ElectronIndx = 0;
   SuperCluster_energy = 0;
   SuperCluster_eta = 0;
   SuperCluster_clcx = 0;
   SuperCluster_clcy = 0;
   SuperCluster_clcz = 0;
   SuperCluster_nRHXtals = 0;
   SuperCluster_ObjectPdgId = 0;
   SuperCluster_phi = 0;
   SuperCluster_PhotonIndx = 0;
   SuperCluster_rhFracs = 0;
   SuperCluster_rhIds = 0;
   SuperCluster_XtalSeedID = 0;
   SuperCluster_nHFXtals = 0;
   SuperCluster_SeedTime = 0;
   SuperCluster_TrackIndx = 0;
   SuperCluster_x_calo = 0;
   SuperCluster_y_calo = 0;
   SuperCluster_z_calo = 0;
   Electron_DetaSCTV = 0;
   Electron_DphiSCTV = 0;
   Electron_energy = 0;
   Electron_eta = 0;
   Electron_genIdx = 0;
   Electron_genSigWZId = 0;
   Electron_genSigXMomId = 0;
   Electron_HOE = 0;
   Electron_isLVeto = 0;
   Electron_isLoose = 0;
   Electron_isMedium = 0;
   Electron_isPrompt = 0;
   Electron_isVeto = 0;
   Electron_phi = 0;
   Electron_pt = 0;
   Electron_px = 0;
   Electron_py = 0;
   Electron_pz = 0;
   Electron_seedTOFTime = 0;
   Electron_Sieie = 0;
   Electron_trackz = 0;
   Electron_Vdetaseed = 0;
   Electron_Vdpscvc = 0;
   Electron_Vhoec = 0;
   Electron_Vmistrack = 0;
   Electron_Vooemoop = 0;
   Electron_VrelIsoWithEA = 0;
   Electron_Vsieiec = 0;
   Electron_hasGenMatch = 0;
   Electron_isLWZP = 0;
   Electron_passConversionVeto = 0;
   Electron_passPrompt = 0;
   Electron_scIndex = 0;
   Electron_hasSVMatch = 0;
   GenJet_energy = 0;
   GenJet_eta = 0;
   GenJet_mass = 0;
   GenJet_phi = 0;
   GenJet_pt = 0;
   Gen_charge = 0;
   Gen_energy = 0;
   Gen_eta = 0;
   Gen_GMomPdgId = 0;
   Gen_isLWZQ = 0;
   Gen_isLWZX = 0;
   Gen_mass = 0;
   Gen_matchDe = 0;
   Gen_matchDr = 0;
   Gen_momDisplacment = 0;
   Gen_MomEnergy = 0;
   Gen_motherIdx = 0;
   Gen_MomPdgId = 0;
   Gen_MomPx = 0;
   Gen_MomPy = 0;
   Gen_MomPz = 0;
   Gen_MomVx = 0;
   Gen_MomVy = 0;
   Gen_MomVz = 0;
   Gen_pdgId = 0;
   Gen_phi = 0;
   Gen_pt = 0;
   Gen_px = 0;
   Gen_py = 0;
   Gen_pz = 0;
   Gen_status = 0;
   Gen_susEvtType = 0;
   Gen_susId = 0;
   Gen_vx = 0;
   Gen_vy = 0;
   Gen_vz = 0;
   Jet_area = 0;
   Jet_chEmEF = 0;
   Jet_chHEF = 0;
   Jet_chHM = 0;
   Jet_drRhIds = 0;
   Jet_energy = 0;
   Jet_eta = 0;
   Jet_genJetLlpDr = 0;
   Jet_genDptMatch = 0;
   Jet_genDrMatch = 0;
   Jet_genEnergy = 0;
   Jet_genEta = 0;
   Jet_genImpactAngle = 0;
   Jet_genJetIdx = 0;
   Jet_genJetLlpId = 0;
   Jet_genJetLlpRp = 0;
   Jet_genPhi = 0;
   Jet_genPt = 0;
   Jet_genQrkLlpDr = 0;
   Jet_genQrkLlpId = 0;
   Jet_genQrkLlpRp = 0;
   Jet_genTOF = 0;
   Jet_genTime = 0;
   Jet_genTimeLLP = 0;
   Jet_idLoose = 0;
   Jet_idTight = 0;
   Jet_idTightLepVeto = 0;
   Jet_passLegacyCoverage = 0;
   Jet_mass = 0;
   Jet_muEF = 0;
   Jet_muonSubtrDeltaEta = 0;
   Jet_muonSubtrDeltaPhi = 0;
   Jet_muonSubtrFactor = 0;
   Jet_muonSubtrRawEta = 0;
   Jet_muonSubtrRawPhi = 0;
   Jet_muonSubtrRawPt = 0;
   Jet_neEmEF = 0;
   Jet_neHEF = 0;
   Jet_neHM = 0;
   Jet_egIndxs = 0;
   Jet_phi = 0;
   Jet_pt = 0;
   Jet_puIdDisc = 0;
   Jet_puIdLoose = 0;
   Jet_puIdMedium = 0;
   Jet_puIdTight = 0;
   Jet_rawFactor = 0;
   Jet_nConstituents = 0;
   PuppiJet_area = 0;
   PuppiJet_chEmEF = 0;
   PuppiJet_chHEF = 0;
   PuppiJet_chHM = 0;
   PuppiJet_drRhIds = 0;
   PuppiJet_energy = 0;
   PuppiJet_eta = 0;
   PuppiJet_genJetLlpDr = 0;
   PuppiJet_genDptMatch = 0;
   PuppiJet_genDrMatch = 0;
   PuppiJet_genEnergy = 0;
   PuppiJet_genEta = 0;
   PuppiJet_genImpactAngle = 0;
   PuppiJet_genJetIdx = 0;
   PuppiJet_genJetLlpId = 0;
   PuppiJet_genJetLlpRp = 0;
   PuppiJet_genPhi = 0;
   PuppiJet_genPt = 0;
   PuppiJet_genQrkLlpDr = 0;
   PuppiJet_genQrkLlpId = 0;
   PuppiJet_genQrkLlpRp = 0;
   PuppiJet_genTOF = 0;
   PuppiJet_genTime = 0;
   PuppiJet_genTimeLLP = 0;
   PuppiJet_idLoose = 0;
   PuppiJet_idTight = 0;
   PuppiJet_idTightLepVeto = 0;
   PuppiJet_passLegacyCoverage = 0;
   PuppiJet_mass = 0;
   PuppiJet_muEF = 0;
   PuppiJet_muonSubtrDeltaEta = 0;
   PuppiJet_muonSubtrDeltaPhi = 0;
   PuppiJet_muonSubtrFactor = 0;
   PuppiJet_muonSubtrRawEta = 0;
   PuppiJet_muonSubtrRawPhi = 0;
   PuppiJet_muonSubtrRawPt = 0;
   PuppiJet_neEmEF = 0;
   PuppiJet_neHEF = 0;
   PuppiJet_neHM = 0;
   PuppiJet_egIndxs = 0;
   PuppiJet_phi = 0;
   PuppiJet_pt = 0;
   PuppiJet_puIdBitmap = 0;
   PuppiJet_puIdDisc = 0;
   PuppiJet_puIdLoose = 0;
   PuppiJet_puIdMedium = 0;
   PuppiJet_puIdTight = 0;
   PuppiJet_rawFactor = 0;
   PuppiJet_nConstituents = 0;
   Muon_energy = 0;
   Muon_eta = 0;
   Muon_genIdx = 0;
   Muon_genSigWZId = 0;
   Muon_genSigXMomId = 0;
   Muon_isPromptMuon = 0;
   Muon_phi = 0;
   Muon_pt = 0;
   Muon_px = 0;
   Muon_py = 0;
   Muon_pz = 0;
   Muon_hasGenMatch = 0;
   Muon_isGlobalMuon = 0;
   Muon_isLWZP = 0;
   Muon_isPFMuon = 0;
   Muon_isStandAloneMuon = 0;
   Muon_isTrackerMuon = 0;
   Muon_isLoose = 0;
   Muon_isMedium = 0;
   Muon_passPrompt = 0;
   Muon_hasSVMatch = 0;
   Muon_isTight = 0;
   Photon_ecalRHSumEtConeDR04 = 0;
   Photon_energy = 0;
   Photon_energyErr = 0;
   Photon_eta = 0;
   Photon_excluded = 0;
   Photon_genIdx = 0;
   Photon_genSigXMomId = 0;
   Photon_hadOverEM = 0;
   Photon_hadTowOverEM = 0;
   Photon_hcalTowerSumEtBcConeDR04 = 0;
   Photon_hcalTowerSumEtConeDR04 = 0;
   Photon_isOot = 0;
   Photon_nTrkHollowConeDR04 = 0;
   Photon_nTrkSolidConeDR04 = 0;
   Photon_cutBasedLoose = 0;
   Photon_cutBasedMedium = 0;
   Photon_cutBasedTight = 0;
   Photon_mvaID_WP80 = 0;
   Photon_mvaID_WP90 = 0;
   Photon_phi = 0;
   Photon_pt = 0;
   Photon_px = 0;
   Photon_py = 0;
   Photon_pz = 0;
   Photon_r9 = 0;
   Photon_s4 = 0;
   Photon_seedTOFTime = 0;
   Photon_SigmaIEtaIEta = 0;
   Photon_trkSumPtHollowConeDR03 = 0;
   Photon_trkSumPtHollowConeDR04 = 0;
   Photon_trkSumPtSolidConeDR04 = 0;
   Photon_ecalPFClusterIso = 0;
   Photon_electronVeto = 0;
   hasConversionTracks = 0;
   Photon_pixelSeed = 0;
   Photon_hcalPFClusterIso = 0;
   Photon_Hoe_PUcorr = 0;
   Photon_isSelect = 0;
   Photon_pfChargedIso = 0;
   Photon_pfChargedIsoPFPV = 0;
   Photon_pfChargedIsoWorstVtx = 0;
   Photon_pfPhoIso03 = 0;
   pfRelIso03_all_quadratic = 0;
   pfRelIso03_chg_quadratic = 0;
   Photon_scIndex = 0;
   Photon_sieie = 0;
   Photon_sieip = 0;
   Photon_sipip = 0;
   Track_absIso = 0;
   Track_charge = 0;
   Track_chi2 = 0;
   Track_dxy = 0;
   Track_ecalDetIds = 0;
   Track_eta = 0;
   Track_etaError = 0;
   Track_hcalDetIds = 0;
   Track_ip2D = 0;
   Track_ip3D = 0;
   Track_isGenTrack = 0;
   Track_lambda = 0;
   Track_miniRelIso = 0;
   Track_pdgId = 0;
   Track_mrelisolep = 0;
   Track_nLostHits = 0;
   Track_nValidHits = 0;
   Track_ndof = 0;
   Track_normalizedChi2 = 0;
   Track_p = 0;
   Track_pathLength = 0;
   Track_phi = 0;
   Track_phiError = 0;
   Track_pt = 0;
   Track_ptError = 0;
   Track_px = 0;
   Track_py = 0;
   Track_pz = 0;
   Track_qoverp = 0;
   Track_qualityMask = 0;
   Track_relIso = 0;
   Track_relisolep = 0;
   Track_scIndexs = 0;
   Track_sip2D = 0;
   Track_sip3D = 0;
   Track_theta = 0;
   Track_vx = 0;
   Track_vy = 0;
   Track_vz = 0;
   // Set branch addresses and branch pointers
   if (!tree) return;
   fChain = tree;
   fCurrent = -1;
   fChain->SetMakeClass(1);

   fChain->SetBranchAddress("GenVertex_dxy", &GenVertex_dxy, &b_GenVertex_dxy);
   fChain->SetBranchAddress("GenVertex_eta", &GenVertex_eta, &b_GenVertex_eta);
   fChain->SetBranchAddress("GenVertex_isElectron", &GenVertex_isElectron, &b_GenVertex_isElectron);
   fChain->SetBranchAddress("GenVertex_isHadronic", &GenVertex_isHadronic, &b_GenVertex_isHadronic);
   fChain->SetBranchAddress("GenVertex_isMuon", &GenVertex_isMuon, &b_GenVertex_isMuon);
   fChain->SetBranchAddress("GenVertex_mass", &GenVertex_mass, &b_GenVertex_mass);
   fChain->SetBranchAddress("GenVertex_nElectron", &GenVertex_nElectron, &b_GenVertex_nElectron);
   fChain->SetBranchAddress("GenVertex_nHadronic", &GenVertex_nHadronic, &b_GenVertex_nHadronic);
   fChain->SetBranchAddress("GenVertex_nMuon", &GenVertex_nMuon, &b_GenVertex_nMuon);
   fChain->SetBranchAddress("GenVertex_nTotal", &GenVertex_nTotal, &b_GenVertex_nTotal);
   fChain->SetBranchAddress("GenVertex_nTracks", &GenVertex_nTracks, &b_GenVertex_nTracks);
   fChain->SetBranchAddress("GenVertex_p", &GenVertex_p, &b_GenVertex_p);
   fChain->SetBranchAddress("GenVertex_passSelection", &GenVertex_passSelection, &b_GenVertex_passSelection);
   fChain->SetBranchAddress("GenVertex_passSelectionAndCuts", &GenVertex_passSelectionAndCuts, &b_GenVertex_passSelectionAndCuts);
   fChain->SetBranchAddress("GenVertex_phi", &GenVertex_phi, &b_GenVertex_phi);
   fChain->SetBranchAddress("GenVertex_pt", &GenVertex_pt, &b_GenVertex_pt);
   fChain->SetBranchAddress("GenVertex_px", &GenVertex_px, &b_GenVertex_px);
   fChain->SetBranchAddress("GenVertex_py", &GenVertex_py, &b_GenVertex_py);
   fChain->SetBranchAddress("GenVertex_pz", &GenVertex_pz, &b_GenVertex_pz);
   fChain->SetBranchAddress("GenVertex_x", &GenVertex_x, &b_GenVertex_x);
   fChain->SetBranchAddress("GenVertex_y", &GenVertex_y, &b_GenVertex_y);
   fChain->SetBranchAddress("GenVertex_z", &GenVertex_z, &b_GenVertex_z);
   fChain->SetBranchAddress("VertexTrack_SCDR", &VertexTrack_SCDR, &b_VertexTrack_SCDR);
   fChain->SetBranchAddress("VertexTrack_energySC", &VertexTrack_energySC, &b_VertexTrack_energySC);
   fChain->SetBranchAddress("VertexTrack_isSignalElectron", &VertexTrack_isSignalElectron, &b_VertexTrack_isSignalElectron);
   fChain->SetBranchAddress("VertexTrack_isSignalMuon", &VertexTrack_isSignalMuon, &b_VertexTrack_isSignalMuon);
   fChain->SetBranchAddress("VertexTrack_isSignalTrack", &VertexTrack_isSignalTrack, &b_VertexTrack_isSignalTrack);
   fChain->SetBranchAddress("VertexTrack_pathLength", &VertexTrack_pathLength, &b_VertexTrack_pathLength);
   fChain->SetBranchAddress("VertexTrack_ratioPToEnergySC", &VertexTrack_ratioPToEnergySC, &b_VertexTrack_ratioPToEnergySC);
   fChain->SetBranchAddress("VertexTrack_shift3DAfterTrackRemoval", &VertexTrack_shift3DAfterTrackRemoval, &b_VertexTrack_shift3DAfterTrackRemoval);
   fChain->SetBranchAddress("VertexTrack_shiftDzAfterTrackRemoval", &VertexTrack_shiftDzAfterTrackRemoval, &b_VertexTrack_shiftDzAfterTrackRemoval);
   fChain->SetBranchAddress("VertexTrack_trackCompatibility", &VertexTrack_trackCompatibility, &b_VertexTrack_trackCompatibility);
   fChain->SetBranchAddress("VertexTrack_trackCosTheta", &VertexTrack_trackCosTheta, &b_VertexTrack_trackCosTheta);
   fChain->SetBranchAddress("VertexTrack_trackCosThetaAtCM", &VertexTrack_trackCosThetaAtCM, &b_VertexTrack_trackCosThetaAtCM);
   fChain->SetBranchAddress("VertexTrack_trackIndex", &VertexTrack_trackIndex, &b_VertexTrack_trackIndex);
   fChain->SetBranchAddress("VertexTrack_vertexIndex", &VertexTrack_vertexIndex, &b_VertexTrack_vertexIndex);
   fChain->SetBranchAddress("Vertex_chi2", &Vertex_chi2, &b_Vertex_chi2);
   fChain->SetBranchAddress("Vertex_cosTheta", &Vertex_cosTheta, &b_Vertex_cosTheta);
   fChain->SetBranchAddress("Vertex_cxx", &Vertex_cxx, &b_Vertex_cxx);
   fChain->SetBranchAddress("Vertex_cxy", &Vertex_cxy, &b_Vertex_cxy);
   fChain->SetBranchAddress("Vertex_cxz", &Vertex_cxz, &b_Vertex_cxz);
   fChain->SetBranchAddress("Vertex_cyy", &Vertex_cyy, &b_Vertex_cyy);
   fChain->SetBranchAddress("Vertex_cyz", &Vertex_cyz, &b_Vertex_cyz);
   fChain->SetBranchAddress("Vertex_czz", &Vertex_czz, &b_Vertex_czz);
   fChain->SetBranchAddress("Vertex_decayAngle", &Vertex_decayAngle, &b_Vertex_decayAngle);
   fChain->SetBranchAddress("Vertex_dxy", &Vertex_dxy, &b_Vertex_dxy);
   fChain->SetBranchAddress("Vertex_dxyError", &Vertex_dxyError, &b_Vertex_dxyError);
   fChain->SetBranchAddress("Vertex_eta", &Vertex_eta, &b_Vertex_eta);
   fChain->SetBranchAddress("Vertex_genVertexIndex", &Vertex_genVertexIndex, &b_Vertex_genVertexIndex);
   fChain->SetBranchAddress("Vertex_isBronze", &Vertex_isBronze, &b_Vertex_isBronze);
   fChain->SetBranchAddress("Vertex_isGold", &Vertex_isGold, &b_Vertex_isGold);
   fChain->SetBranchAddress("Vertex_isSilver", &Vertex_isSilver, &b_Vertex_isSilver);
   fChain->SetBranchAddress("Vertex_isUnique", &Vertex_isUnique, &b_Vertex_isUnique);
   fChain->SetBranchAddress("Vertex_mass", &Vertex_mass, &b_Vertex_mass);
   fChain->SetBranchAddress("Vertex_matchRatio", &Vertex_matchRatio, &b_Vertex_matchRatio);
   fChain->SetBranchAddress("Vertex_min3D", &Vertex_min3D, &b_Vertex_min3D);
   fChain->SetBranchAddress("Vertex_nTotal", &Vertex_nTotal, &b_Vertex_nTotal);
   fChain->SetBranchAddress("Vertex_nTracks", &Vertex_nTracks, &b_Vertex_nTracks);
   fChain->SetBranchAddress("Vertex_ndof", &Vertex_ndof, &b_Vertex_ndof);
   fChain->SetBranchAddress("Vertex_nearestGenVertexIndex", &Vertex_nearestGenVertexIndex, &b_Vertex_nearestGenVertexIndex);
   fChain->SetBranchAddress("Vertex_normalizedChi2", &Vertex_normalizedChi2, &b_Vertex_normalizedChi2);
   fChain->SetBranchAddress("Vertex_p", &Vertex_p, &b_Vertex_p);
   fChain->SetBranchAddress("Vertex_passLooseElectronID", &Vertex_passLooseElectronID, &b_Vertex_passLooseElectronID);
   fChain->SetBranchAddress("Vertex_passLooseID", &Vertex_passLooseID, &b_Vertex_passLooseID);
   fChain->SetBranchAddress("Vertex_passLooseMuonID", &Vertex_passLooseMuonID, &b_Vertex_passLooseMuonID);
   fChain->SetBranchAddress("Vertex_phi", &Vertex_phi, &b_Vertex_phi);
   fChain->SetBranchAddress("Vertex_pt", &Vertex_pt, &b_Vertex_pt);
   fChain->SetBranchAddress("Vertex_px", &Vertex_px, &b_Vertex_px);
   fChain->SetBranchAddress("Vertex_py", &Vertex_py, &b_Vertex_py);
   fChain->SetBranchAddress("Vertex_pz", &Vertex_pz, &b_Vertex_pz);
   fChain->SetBranchAddress("Vertex_scMatchRatio", &Vertex_scMatchRatio, &b_Vertex_scMatchRatio);
   fChain->SetBranchAddress("Vertex_sumCharge", &Vertex_sumCharge, &b_Vertex_sumCharge);
   fChain->SetBranchAddress("Vertex_time", &Vertex_time, &b_Vertex_time);
   fChain->SetBranchAddress("Vertex_x", &Vertex_x, &b_Vertex_x);
   fChain->SetBranchAddress("Vertex_y", &Vertex_y, &b_Vertex_y);
   fChain->SetBranchAddress("Vertex_z", &Vertex_z, &b_Vertex_z);
   fChain->SetBranchAddress("ECALRecHit_energy", &ECALRecHit_energy, &b_ECALRecHit_energy);
   fChain->SetBranchAddress("ECALRecHit_ID", &ECALRecHit_ID, &b_ECALRecHit_ID);
   fChain->SetBranchAddress("ECALRecHit_swCross", &ECALRecHit_swCross, &b_ECALRecHit_swCross);
   fChain->SetBranchAddress("ECALRecHit_0TOF", &ECALRecHit_0TOF, &b_ECALRecHit_0TOF);
   fChain->SetBranchAddress("ECALRecHit_pvTOF", &ECALRecHit_pvTOF, &b_ECALRecHit_pvTOF);
   fChain->SetBranchAddress("ECALRecHit_time", &ECALRecHit_time, &b_ECALRecHit_time);
   fChain->SetBranchAddress("ECALRecHit_timeError", &ECALRecHit_timeError, &b_ECALRecHit_timeError);
   fChain->SetBranchAddress("ECALRecHit_UnCorrTime", &ECALRecHit_UnCorrTime, &b_ECALRecHit_UnCorrTime);
   fChain->SetBranchAddress("ECALRecHit_amplitude", &ECALRecHit_amplitude, &b_ECALRecHit_amplitude);
   fChain->SetBranchAddress("ECALRecHit_ampres", &ECALRecHit_ampres, &b_ECALRecHit_ampres);
   fChain->SetBranchAddress("BeamSpot_X", &BeamSpot_X, &b_BeamSpot_X);
   fChain->SetBranchAddress("BeamSpot_Y", &BeamSpot_Y, &b_BeamSpot_Y);
   fChain->SetBranchAddress("BeamSpot_Z", &BeamSpot_Z, &b_BeamSpot_Z);
   fChain->SetBranchAddress("ECALRecHit_bsx", &ECALRecHit_bsx, &b_ECALRecHit_bsx);
   fChain->SetBranchAddress("ECALRecHit_bsy", &ECALRecHit_bsy, &b_ECALRecHit_bsy);
   fChain->SetBranchAddress("ECALRecHit_bsz", &ECALRecHit_bsz, &b_ECALRecHit_bsz);
   fChain->SetBranchAddress("ECALRecHit_eta", &ECALRecHit_eta, &b_ECALRecHit_eta);
   fChain->SetBranchAddress("ECALRecHit_hasGS1", &ECALRecHit_hasGS1, &b_ECALRecHit_hasGS1);
   fChain->SetBranchAddress("ECALRecHit_hasGS6", &ECALRecHit_hasGS6, &b_ECALRecHit_hasGS6);
   fChain->SetBranchAddress("ECALRecHit_isDead", &ECALRecHit_isDead, &b_ECALRecHit_isDead);
   fChain->SetBranchAddress("ECALRecHit_isDiWrd", &ECALRecHit_isDiWrd, &b_ECALRecHit_isDiWrd);
   fChain->SetBranchAddress("ECALRecHit_isOOT", &ECALRecHit_isOOT, &b_ECALRecHit_isOOT);
   fChain->SetBranchAddress("ECALRecHit_isOther", &ECALRecHit_isOther, &b_ECALRecHit_isOther);
   fChain->SetBranchAddress("ECALRecHit_isPoor", &ECALRecHit_isPoor, &b_ECALRecHit_isPoor);
   fChain->SetBranchAddress("ECALRecHit_isRecov", &ECALRecHit_isRecov, &b_ECALRecHit_isRecov);
   fChain->SetBranchAddress("ECALRecHit_isTimeValid", &ECALRecHit_isTimeValid, &b_ECALRecHit_isTimeValid);
   fChain->SetBranchAddress("ECALRecHit_isWrd", &ECALRecHit_isWrd, &b_ECALRecHit_isWrd);
   fChain->SetBranchAddress("ECALRecHit_phi", &ECALRecHit_phi, &b_ECALRecHit_phi);
   fChain->SetBranchAddress("ECALRecHit_precentUsed", &ECALRecHit_precentUsed, &b_ECALRecHit_precentUsed);
   fChain->SetBranchAddress("ECALRecHit_rhx", &ECALRecHit_rhx, &b_ECALRecHit_rhx);
   fChain->SetBranchAddress("ECALRecHit_rhy", &ECALRecHit_rhy, &b_ECALRecHit_rhy);
   fChain->SetBranchAddress("ECALRecHit_rhz", &ECALRecHit_rhz, &b_ECALRecHit_rhz);
   fChain->SetBranchAddress("SuperCluster_covEtaEta", &SuperCluster_covEtaEta, &b_SuperCluster_covEtaEta);
   fChain->SetBranchAddress("SuperCluster_covEtaPhi", &SuperCluster_covEtaPhi, &b_SuperCluster_covEtaPhi);
   fChain->SetBranchAddress("SuperCluster_covPhiPhi", &SuperCluster_covPhiPhi, &b_SuperCluster_covPhiPhi);
   fChain->SetBranchAddress("SuperCluster_energyRaw", &SuperCluster_energyRaw, &b_SuperCluster_energyRaw);
   fChain->SetBranchAddress("SuperCluster_etaWidth", &SuperCluster_etaWidth, &b_SuperCluster_etaWidth);
   fChain->SetBranchAddress("SuperCluster_excluded", &SuperCluster_excluded, &b_SuperCluster_excluded);
   fChain->SetBranchAddress("SuperCluster_seedIsEB", &SuperCluster_seedIsEB, &b_SuperCluster_seedIsEB);
   fChain->SetBranchAddress("SuperCluster_isScEtaEB", &SuperCluster_isScEtaEB, &b_SuperCluster_isScEtaEB);
   fChain->SetBranchAddress("SuperCluster_isScEtaEE", &SuperCluster_isScEtaEE, &b_SuperCluster_isScEtaEE);
   fChain->SetBranchAddress("SuperCluster_isOot", &SuperCluster_isOot, &b_SuperCluster_isOot);
   fChain->SetBranchAddress("SuperCluster_original", &SuperCluster_original, &b_SuperCluster_original);
   fChain->SetBranchAddress("SuperCluster_phiWidth", &SuperCluster_phiWidth, &b_SuperCluster_phiWidth);
   fChain->SetBranchAddress("SuperCluster_salp", &SuperCluster_salp, &b_SuperCluster_salp);
   fChain->SetBranchAddress("SuperCluster_smaj", &SuperCluster_smaj, &b_SuperCluster_smaj);
   fChain->SetBranchAddress("SuperCluster_smin", &SuperCluster_smin, &b_SuperCluster_smin);
   fChain->SetBranchAddress("SuperCluster_seediEtaOriX", &SuperCluster_seediEtaOriX, &b_SuperCluster_seediEtaOriX);
   fChain->SetBranchAddress("SuperCluster_seediPhiOriY", &SuperCluster_seediPhiOriY, &b_SuperCluster_seediPhiOriY);
   fChain->SetBranchAddress("SuperCluster_nBasicClusters", &SuperCluster_nBasicClusters, &b_SuperCluster_nBasicClusters);
   fChain->SetBranchAddress("SuperCluster_ElectronIndx", &SuperCluster_ElectronIndx, &b_SuperCluster_ElectronIndx);
   fChain->SetBranchAddress("SuperCluster_energy", &SuperCluster_energy, &b_SuperCluster_energy);
   fChain->SetBranchAddress("SuperCluster_eta", &SuperCluster_eta, &b_SuperCluster_eta);
   fChain->SetBranchAddress("SuperCluster_clcx", &SuperCluster_clcx, &b_SuperCluster_clcx);
   fChain->SetBranchAddress("SuperCluster_clcy", &SuperCluster_clcy, &b_SuperCluster_clcy);
   fChain->SetBranchAddress("SuperCluster_clcz", &SuperCluster_clcz, &b_SuperCluster_clcz);
   fChain->SetBranchAddress("SuperCluster_nSuperCluster", &SuperCluster_nSuperCluster, &b_SuperCluster_nSuperCluster);
   fChain->SetBranchAddress("SuperCluster_nRHXtals", &SuperCluster_nRHXtals, &b_SuperCluster_nRHXtals);
   fChain->SetBranchAddress("SuperCluster_ObjectPdgId", &SuperCluster_ObjectPdgId, &b_SuperCluster_ObjectPdgId);
   fChain->SetBranchAddress("SuperCluster_phi", &SuperCluster_phi, &b_SuperCluster_phi);
   fChain->SetBranchAddress("SuperCluster_PhotonIndx", &SuperCluster_PhotonIndx, &b_SuperCluster_PhotonIndx);
   fChain->SetBranchAddress("SuperCluster_rhFracs", &SuperCluster_rhFracs, &b_SuperCluster_rhFracs);
   fChain->SetBranchAddress("SuperCluster_rhIds", &SuperCluster_rhIds, &b_SuperCluster_rhIds);
   fChain->SetBranchAddress("SuperCluster_XtalSeedID", &SuperCluster_XtalSeedID, &b_SuperCluster_XtalSeedID);
   fChain->SetBranchAddress("SuperCluster_nHFXtals", &SuperCluster_nHFXtals, &b_SuperCluster_nHFXtals);
   fChain->SetBranchAddress("SuperCluster_SeedTime", &SuperCluster_SeedTime, &b_SuperCluster_SeedTime);
   fChain->SetBranchAddress("SuperCluster_TrackIndx", &SuperCluster_TrackIndx, &b_SuperCluster_TrackIndx);
   fChain->SetBranchAddress("SuperCluster_x_calo", &SuperCluster_x_calo, &b_SuperCluster_x_calo);
   fChain->SetBranchAddress("SuperCluster_y_calo", &SuperCluster_y_calo, &b_SuperCluster_y_calo);
   fChain->SetBranchAddress("SuperCluster_z_calo", &SuperCluster_z_calo, &b_SuperCluster_z_calo);
   fChain->SetBranchAddress("Electron_DetaSCTV", &Electron_DetaSCTV, &b_Electron_DetaSCTV);
   fChain->SetBranchAddress("Electron_DphiSCTV", &Electron_DphiSCTV, &b_Electron_DphiSCTV);
   fChain->SetBranchAddress("Electron_energy", &Electron_energy, &b_Electron_energy);
   fChain->SetBranchAddress("Electron_eta", &Electron_eta, &b_Electron_eta);
   fChain->SetBranchAddress("Electron_genIdx", &Electron_genIdx, &b_Electron_genIdx);
   fChain->SetBranchAddress("Electron_genSigWZId", &Electron_genSigWZId, &b_Electron_genSigWZId);
   fChain->SetBranchAddress("Electron_genSigXMomId", &Electron_genSigXMomId, &b_Electron_genSigXMomId);
   fChain->SetBranchAddress("Electron_HOE", &Electron_HOE, &b_Electron_HOE);
   fChain->SetBranchAddress("Electron_isLVeto", &Electron_isLVeto, &b_Electron_isLVeto);
   fChain->SetBranchAddress("Electron_isLoose", &Electron_isLoose, &b_Electron_isLoose);
   fChain->SetBranchAddress("Electron_isMedium", &Electron_isMedium, &b_Electron_isMedium);
   fChain->SetBranchAddress("Electron_isPrompt", &Electron_isPrompt, &b_Electron_isPrompt);
   fChain->SetBranchAddress("Electron_isVeto", &Electron_isVeto, &b_Electron_isVeto);
   fChain->SetBranchAddress("Electron_phi", &Electron_phi, &b_Electron_phi);
   fChain->SetBranchAddress("Electron_pt", &Electron_pt, &b_Electron_pt);
   fChain->SetBranchAddress("Electron_px", &Electron_px, &b_Electron_px);
   fChain->SetBranchAddress("Electron_py", &Electron_py, &b_Electron_py);
   fChain->SetBranchAddress("Electron_pz", &Electron_pz, &b_Electron_pz);
   fChain->SetBranchAddress("Electron_seedTOFTime", &Electron_seedTOFTime, &b_Electron_seedTOFTime);
   fChain->SetBranchAddress("Electron_Sieie", &Electron_Sieie, &b_Electron_Sieie);
   fChain->SetBranchAddress("Electron_trackz", &Electron_trackz, &b_Electron_trackz);
   fChain->SetBranchAddress("Electron_Vdetaseed", &Electron_Vdetaseed, &b_Electron_Vdetaseed);
   fChain->SetBranchAddress("Electron_Vdpscvc", &Electron_Vdpscvc, &b_Electron_Vdpscvc);
   fChain->SetBranchAddress("Electron_Vhoec", &Electron_Vhoec, &b_Electron_Vhoec);
   fChain->SetBranchAddress("Electron_Vmistrack", &Electron_Vmistrack, &b_Electron_Vmistrack);
   fChain->SetBranchAddress("Electron_Vooemoop", &Electron_Vooemoop, &b_Electron_Vooemoop);
   fChain->SetBranchAddress("Electron_VrelIsoWithEA", &Electron_VrelIsoWithEA, &b_Electron_VrelIsoWithEA);
   fChain->SetBranchAddress("Electron_Vsieiec", &Electron_Vsieiec, &b_Electron_Vsieiec);
   fChain->SetBranchAddress("Electron_hasGenMatch", &Electron_hasGenMatch, &b_Electron_hasGenMatch);
   fChain->SetBranchAddress("Electron_isLWZP", &Electron_isLWZP, &b_Electron_isLWZP);
   fChain->SetBranchAddress("Electron_nElectrons", &Electron_nElectrons, &b_Electron_nElectrons);
   fChain->SetBranchAddress("Electron_nGenMatch", &Electron_nGenMatch, &b_Electron_nGenMatch);
   fChain->SetBranchAddress("Electron_nPrompt", &Electron_nPrompt, &b_Electron_nPrompt);
   fChain->SetBranchAddress("Electron_nSVMatched", &Electron_nSVMatched, &b_Electron_nSVMatched);
   fChain->SetBranchAddress("Electron_nSelElectrons", &Electron_nSelElectrons, &b_Electron_nSelElectrons);
   fChain->SetBranchAddress("Electron_passConversionVeto", &Electron_passConversionVeto, &b_Electron_passConversionVeto);
   fChain->SetBranchAddress("Electron_passPrompt", &Electron_passPrompt, &b_Electron_passPrompt);
   fChain->SetBranchAddress("Electron_scIndex", &Electron_scIndex, &b_Electron_scIndex);
   fChain->SetBranchAddress("Electron_hasSVMatch", &Electron_hasSVMatch, &b_Electron_hasSVMatch);
   fChain->SetBranchAddress("Flag_BadChargedCandidateFilter", &Flag_BadChargedCandidateFilter, &b_Flag_BadChargedCandidateFilter);
   fChain->SetBranchAddress("Flag_BadChargedCandidateSummer16Filter", &Flag_BadChargedCandidateSummer16Filter, &b_Flag_BadChargedCandidateSummer16Filter);
   fChain->SetBranchAddress("Flag_BadPFMuonDzFilter", &Flag_BadPFMuonDzFilter, &b_Flag_BadPFMuonDzFilter);
   fChain->SetBranchAddress("Flag_BadPFMuonFilter", &Flag_BadPFMuonFilter, &b_Flag_BadPFMuonFilter);
   fChain->SetBranchAddress("Flag_BadPFMuonSummer16Filter", &Flag_BadPFMuonSummer16Filter, &b_Flag_BadPFMuonSummer16Filter);
   fChain->SetBranchAddress("Flag_CSCTightHalo2015Filter", &Flag_CSCTightHalo2015Filter, &b_Flag_CSCTightHalo2015Filter);
   fChain->SetBranchAddress("Flag_CSCTightHaloFilter", &Flag_CSCTightHaloFilter, &b_Flag_CSCTightHaloFilter);
   fChain->SetBranchAddress("Flag_CSCTightHaloTrkMuUnvetoFilter", &Flag_CSCTightHaloTrkMuUnvetoFilter, &b_Flag_CSCTightHaloTrkMuUnvetoFilter);
   fChain->SetBranchAddress("Flag_EcalDeadCellBoundaryEnergyFilter", &Flag_EcalDeadCellBoundaryEnergyFilter, &b_Flag_EcalDeadCellBoundaryEnergyFilter);
   fChain->SetBranchAddress("Flag_EcalDeadCellTriggerPrimitiveFilter", &Flag_EcalDeadCellTriggerPrimitiveFilter, &b_Flag_EcalDeadCellTriggerPrimitiveFilter);
   fChain->SetBranchAddress("Flag_HBHENoiseFilter", &Flag_HBHENoiseFilter, &b_Flag_HBHENoiseFilter);
   fChain->SetBranchAddress("Flag_HBHENoiseIsoFilter", &Flag_HBHENoiseIsoFilter, &b_Flag_HBHENoiseIsoFilter);
   fChain->SetBranchAddress("Flag_HcalStripHaloFilter", &Flag_HcalStripHaloFilter, &b_Flag_HcalStripHaloFilter);
   fChain->SetBranchAddress("Flag_METFilters", &Flag_METFilters, &b_Flag_METFilters);
   fChain->SetBranchAddress("Flag_chargedHadronTrackResolutionFilter", &Flag_chargedHadronTrackResolutionFilter, &b_Flag_chargedHadronTrackResolutionFilter);
   fChain->SetBranchAddress("Flag_ecalBadCalibFilter", &Flag_ecalBadCalibFilter, &b_Flag_ecalBadCalibFilter);
   fChain->SetBranchAddress("Flag_ecalLaserCorrFilter", &Flag_ecalLaserCorrFilter, &b_Flag_ecalLaserCorrFilter);
   fChain->SetBranchAddress("Flag_eeBadScFilter", &Flag_eeBadScFilter, &b_Flag_eeBadScFilter);
   fChain->SetBranchAddress("Flag_globalSuperTightHalo2016Filter", &Flag_globalSuperTightHalo2016Filter, &b_Flag_globalSuperTightHalo2016Filter);
   fChain->SetBranchAddress("Flag_globalTightHalo2016Filter", &Flag_globalTightHalo2016Filter, &b_Flag_globalTightHalo2016Filter);
   fChain->SetBranchAddress("Flag_goodVertices", &Flag_goodVertices, &b_Flag_goodVertices);
   fChain->SetBranchAddress("Flag_hcalLaserEventFilter", &Flag_hcalLaserEventFilter, &b_Flag_hcalLaserEventFilter);
   fChain->SetBranchAddress("Flag_hfNoisyHitsFilter", &Flag_hfNoisyHitsFilter, &b_Flag_hfNoisyHitsFilter);
   fChain->SetBranchAddress("Flag_muonBadTrackFilter", &Flag_muonBadTrackFilter, &b_Flag_muonBadTrackFilter);
   fChain->SetBranchAddress("Flag_trkPOGFilters", &Flag_trkPOGFilters, &b_Flag_trkPOGFilters);
   fChain->SetBranchAddress("Flag_trkPOG_logErrorTooManyClusters", &Flag_trkPOG_logErrorTooManyClusters, &b_Flag_trkPOG_logErrorTooManyClusters);
   fChain->SetBranchAddress("Flag_trkPOG_manystripclus53X", &Flag_trkPOG_manystripclus53X, &b_Flag_trkPOG_manystripclus53X);
   fChain->SetBranchAddress("Flag_trkPOG_toomanystripclus53X", &Flag_trkPOG_toomanystripclus53X, &b_Flag_trkPOG_toomanystripclus53X);
   fChain->SetBranchAddress("HLT_PFMET100_PFMHT100_IDTight_v", &HLT_PFMET100_PFMHT100_IDTight_v, &b_HLT_PFMET100_PFMHT100_IDTight_v);
   fChain->SetBranchAddress("HLT_PFMET120_PFMHT120_IDTight_PFHT60_v", &HLT_PFMET120_PFMHT120_IDTight_PFHT60_v, &b_HLT_PFMET120_PFMHT120_IDTight_PFHT60_v);
   fChain->SetBranchAddress("HLT_PFMET120_PFMHT120_IDTight_v", &HLT_PFMET120_PFMHT120_IDTight_v, &b_HLT_PFMET120_PFMHT120_IDTight_v);
   fChain->SetBranchAddress("HLT_PFMET130_PFMHT130_IDTight_v", &HLT_PFMET130_PFMHT130_IDTight_v, &b_HLT_PFMET130_PFMHT130_IDTight_v);
   fChain->SetBranchAddress("HLT_PFMET140_PFMHT140_IDTight_v", &HLT_PFMET140_PFMHT140_IDTight_v, &b_HLT_PFMET140_PFMHT140_IDTight_v);
   fChain->SetBranchAddress("HLT_PFMET90_PFMHT90_IDTight_v", &HLT_PFMET90_PFMHT90_IDTight_v, &b_HLT_PFMET90_PFMHT90_IDTight_v);
   fChain->SetBranchAddress("HLT_PFMETNoMu100_PFMHTNoMu100_IDTight_v", &HLT_PFMETNoMu100_PFMHTNoMu100_IDTight_v, &b_HLT_PFMETNoMu100_PFMHTNoMu100_IDTight_v);
   fChain->SetBranchAddress("HLT_PFMETNoMu120_PFMHTNoMu120_IDTight_PFHT60_v", &HLT_PFMETNoMu120_PFMHTNoMu120_IDTight_PFHT60_v, &b_HLT_PFMETNoMu120_PFMHTNoMu120_IDTight_PFHT60_v);
   fChain->SetBranchAddress("HLT_PFMETNoMu120_PFMHTNoMu120_IDTight_v", &HLT_PFMETNoMu120_PFMHTNoMu120_IDTight_v, &b_HLT_PFMETNoMu120_PFMHTNoMu120_IDTight_v);
   fChain->SetBranchAddress("HLT_PFMETNoMu130_PFMHTNoMu130_IDTight_v", &HLT_PFMETNoMu130_PFMHTNoMu130_IDTight_v, &b_HLT_PFMETNoMu130_PFMHTNoMu130_IDTight_v);
   fChain->SetBranchAddress("HLT_PFMETNoMu140_PFMHTNoMu140_IDTight_v", &HLT_PFMETNoMu140_PFMHTNoMu140_IDTight_v, &b_HLT_PFMETNoMu140_PFMHTNoMu140_IDTight_v);
   fChain->SetBranchAddress("HLT_PFMETNoMu90_PFMHTNoMu90_IDTight_v", &HLT_PFMETNoMu90_PFMHTNoMu90_IDTight_v, &b_HLT_PFMETNoMu90_PFMHTNoMu90_IDTight_v);
   fChain->SetBranchAddress("HLT_Photon20_v", &HLT_Photon20_v, &b_HLT_Photon20_v);
   fChain->SetBranchAddress("Evt_luminosityBlock", &Evt_luminosityBlock, &b_Evt_luminosityBlock);
   fChain->SetBranchAddress("Evt_run", &Evt_run, &b_Evt_run);
   fChain->SetBranchAddress("Evt_event", &Evt_event, &b_Evt_event);
   fChain->SetBranchAddress("Evt_fixedGridRhoAll", &Evt_fixedGridRhoAll, &b_Evt_fixedGridRhoAll);
   fChain->SetBranchAddress("Evt_fixedGridRhoFastjetAll", &Evt_fixedGridRhoFastjetAll, &b_Evt_fixedGridRhoFastjetAll);
   fChain->SetBranchAddress("Evt_fixedGridRhoFastjetAllCalo", &Evt_fixedGridRhoFastjetAllCalo, &b_Evt_fixedGridRhoFastjetAllCalo);
   fChain->SetBranchAddress("Evt_fixedGridRhoFastjetAllTmp", &Evt_fixedGridRhoFastjetAllTmp, &b_Evt_fixedGridRhoFastjetAllTmp);
   fChain->SetBranchAddress("Evt_fixedGridRhoFastjetCentral", &Evt_fixedGridRhoFastjetCentral, &b_Evt_fixedGridRhoFastjetCentral);
   fChain->SetBranchAddress("Evt_fixedGridRhoFastjetCentralCalo", &Evt_fixedGridRhoFastjetCentralCalo, &b_Evt_fixedGridRhoFastjetCentralCalo);
   fChain->SetBranchAddress("Evt_fixedGridRhoFastjetCentralChargedPileUp", &Evt_fixedGridRhoFastjetCentralChargedPileUp, &b_Evt_fixedGridRhoFastjetCentralChargedPileUp);
   fChain->SetBranchAddress("Evt_fixedGridRhoFastjetCentralNeutral", &Evt_fixedGridRhoFastjetCentralNeutral, &b_Evt_fixedGridRhoFastjetCentralNeutral);
   fChain->SetBranchAddress("PV_npvs", &PV_npvs, &b_PV_npvs);
   fChain->SetBranchAddress("PV_x", &PV_x, &b_PV_x);
   fChain->SetBranchAddress("PV_y", &PV_y, &b_PV_y);
   fChain->SetBranchAddress("PV_z", &PV_z, &b_PV_z);
   fChain->SetBranchAddress("GenJet_energy", &GenJet_energy, &b_GenJet_energy);
   fChain->SetBranchAddress("GenJet_eta", &GenJet_eta, &b_GenJet_eta);
   fChain->SetBranchAddress("GenJet_mass", &GenJet_mass, &b_GenJet_mass);
   fChain->SetBranchAddress("GenJet_phi", &GenJet_phi, &b_GenJet_phi);
   fChain->SetBranchAddress("GenJet_pt", &GenJet_pt, &b_GenJet_pt);
   fChain->SetBranchAddress("Xa_energy", &Xa_energy, &b_Xa_energy);
   fChain->SetBranchAddress("Xa_eta", &Xa_eta, &b_Xa_eta);
   fChain->SetBranchAddress("Xa_mass", &Xa_mass, &b_Xa_mass);
   fChain->SetBranchAddress("Xa_Displacment", &Xa_Displacment, &b_Xa_Displacment);
   fChain->SetBranchAddress("Xa_p", &Xa_p, &b_Xa_p);
   fChain->SetBranchAddress("Xa_pdgId", &Xa_pdgId, &b_Xa_pdgId);
   fChain->SetBranchAddress("Xa_phi", &Xa_phi, &b_Xa_phi);
   fChain->SetBranchAddress("Xa_pt", &Xa_pt, &b_Xa_pt);
   fChain->SetBranchAddress("Xa_vx", &Xa_vx, &b_Xa_vx);
   fChain->SetBranchAddress("Xa_vy", &Xa_vy, &b_Xa_vy);
   fChain->SetBranchAddress("Xa_vz", &Xa_vz, &b_Xa_vz);
   fChain->SetBranchAddress("Xa_beta", &Xa_beta, &b_Xa_beta);
   fChain->SetBranchAddress("Xa_ctau", &Xa_ctau, &b_Xa_ctau);
   fChain->SetBranchAddress("Xb_energy", &Xb_energy, &b_Xb_energy);
   fChain->SetBranchAddress("Xb_eta", &Xb_eta, &b_Xb_eta);
   fChain->SetBranchAddress("Xb_mass", &Xb_mass, &b_Xb_mass);
   fChain->SetBranchAddress("Xb_Displacment", &Xb_Displacment, &b_Xb_Displacment);
   fChain->SetBranchAddress("Xb_p", &Xb_p, &b_Xb_p);
   fChain->SetBranchAddress("Xb_pdgId", &Xb_pdgId, &b_Xb_pdgId);
   fChain->SetBranchAddress("Xb_phi", &Xb_phi, &b_Xb_phi);
   fChain->SetBranchAddress("Xb_pt", &Xb_pt, &b_Xb_pt);
   fChain->SetBranchAddress("Xb_vx", &Xb_vx, &b_Xb_vx);
   fChain->SetBranchAddress("Xb_vy", &Xb_vy, &b_Xb_vy);
   fChain->SetBranchAddress("Xb_vz", &Xb_vz, &b_Xb_vz);
   fChain->SetBranchAddress("Xb_beta", &Xb_beta, &b_Xb_beta);
   fChain->SetBranchAddress("Xb_ctau", &Xb_ctau, &b_Xb_ctau);
   fChain->SetBranchAddress("Evt_fsType", &Evt_fsType, &b_Evt_fsType);
   fChain->SetBranchAddress("Gen_charge", &Gen_charge, &b_Gen_charge);
   fChain->SetBranchAddress("Gen_energy", &Gen_energy, &b_Gen_energy);
   fChain->SetBranchAddress("Gen_eta", &Gen_eta, &b_Gen_eta);
   fChain->SetBranchAddress("Gen_GMomPdgId", &Gen_GMomPdgId, &b_Gen_GMomPdgId);
   fChain->SetBranchAddress("Gen_isLWZQ", &Gen_isLWZQ, &b_Gen_isLWZQ);
   fChain->SetBranchAddress("Gen_isLWZX", &Gen_isLWZX, &b_Gen_isLWZX);
   fChain->SetBranchAddress("Gen_mass", &Gen_mass, &b_Gen_mass);
   fChain->SetBranchAddress("Gen_matchDe", &Gen_matchDe, &b_Gen_matchDe);
   fChain->SetBranchAddress("Gen_matchDr", &Gen_matchDr, &b_Gen_matchDr);
   fChain->SetBranchAddress("Gen_momDisplacment", &Gen_momDisplacment, &b_Gen_momDisplacment);
   fChain->SetBranchAddress("Gen_MomEnergy", &Gen_MomEnergy, &b_Gen_MomEnergy);
   fChain->SetBranchAddress("Gen_motherIdx", &Gen_motherIdx, &b_Gen_motherIdx);
   fChain->SetBranchAddress("Gen_MomPdgId", &Gen_MomPdgId, &b_Gen_MomPdgId);
   fChain->SetBranchAddress("Gen_MomPx", &Gen_MomPx, &b_Gen_MomPx);
   fChain->SetBranchAddress("Gen_MomPy", &Gen_MomPy, &b_Gen_MomPy);
   fChain->SetBranchAddress("Gen_MomPz", &Gen_MomPz, &b_Gen_MomPz);
   fChain->SetBranchAddress("Gen_MomVx", &Gen_MomVx, &b_Gen_MomVx);
   fChain->SetBranchAddress("Gen_MomVy", &Gen_MomVy, &b_Gen_MomVy);
   fChain->SetBranchAddress("Gen_MomVz", &Gen_MomVz, &b_Gen_MomVz);
   fChain->SetBranchAddress("Gen_nTotal", &Gen_nTotal, &b_Gen_nTotal);
   fChain->SetBranchAddress("Gen_pdgId", &Gen_pdgId, &b_Gen_pdgId);
   fChain->SetBranchAddress("Gen_phi", &Gen_phi, &b_Gen_phi);
   fChain->SetBranchAddress("Gen_pt", &Gen_pt, &b_Gen_pt);
   fChain->SetBranchAddress("Gen_px", &Gen_px, &b_Gen_px);
   fChain->SetBranchAddress("Gen_py", &Gen_py, &b_Gen_py);
   fChain->SetBranchAddress("Gen_pz", &Gen_pz, &b_Gen_pz);
   fChain->SetBranchAddress("Gen_status", &Gen_status, &b_Gen_status);
   fChain->SetBranchAddress("Gen_susEvtType", &Gen_susEvtType, &b_Gen_susEvtType);
   fChain->SetBranchAddress("Gen_susId", &Gen_susId, &b_Gen_susId);
   fChain->SetBranchAddress("Gen_vx", &Gen_vx, &b_Gen_vx);
   fChain->SetBranchAddress("Gen_vy", &Gen_vy, &b_Gen_vy);
   fChain->SetBranchAddress("Gen_vz", &Gen_vz, &b_Gen_vz);
   fChain->SetBranchAddress("Evt_genWgt", &Evt_genWgt, &b_Evt_genWgt);
   fChain->SetBranchAddress("Evt_hasLWZQ", &Evt_hasLWZQ, &b_Evt_hasLWZQ);
   fChain->SetBranchAddress("Evt_hasLWZX", &Evt_hasLWZX, &b_Evt_hasLWZX);
   fChain->SetBranchAddress("Evt_isGG", &Evt_isGG, &b_Evt_isGG);
   fChain->SetBranchAddress("Evt_isGH", &Evt_isGH, &b_Evt_isGH);
   fChain->SetBranchAddress("Evt_isGZ", &Evt_isGZ, &b_Evt_isGZ);
   fChain->SetBranchAddress("Evt_isHH", &Evt_isHH, &b_Evt_isHH);
   fChain->SetBranchAddress("Evt_isZH", &Evt_isZH, &b_Evt_isZH);
   fChain->SetBranchAddress("Evt_isZZ", &Evt_isZZ, &b_Evt_isZZ);
   fChain->SetBranchAddress("Evt_nLWZX", &Evt_nLWZX, &b_Evt_nLWZX);
   fChain->SetBranchAddress("Evt_nValidXs", &Evt_nValidXs, &b_Evt_nValidXs);
   fChain->SetBranchAddress("Evt_nXs", &Evt_nXs, &b_Evt_nXs);
   fChain->SetBranchAddress("Jet_area", &Jet_area, &b_Jet_area);
   fChain->SetBranchAddress("Jet_chEmEF", &Jet_chEmEF, &b_Jet_chEmEF);
   fChain->SetBranchAddress("Jet_chHEF", &Jet_chHEF, &b_Jet_chHEF);
   fChain->SetBranchAddress("Jet_chHM", &Jet_chHM, &b_Jet_chHM);
   fChain->SetBranchAddress("Jet_drRhIds", &Jet_drRhIds, &b_Jet_drRhIds);
   fChain->SetBranchAddress("Jet_energy", &Jet_energy, &b_Jet_energy);
   fChain->SetBranchAddress("Jet_eta", &Jet_eta, &b_Jet_eta);
   fChain->SetBranchAddress("Jet_genJetLlpDr", &Jet_genJetLlpDr, &b_Jet_genJetLlpDr);
   fChain->SetBranchAddress("Jet_genDptMatch", &Jet_genDptMatch, &b_Jet_genDptMatch);
   fChain->SetBranchAddress("Jet_genDrMatch", &Jet_genDrMatch, &b_Jet_genDrMatch);
   fChain->SetBranchAddress("Jet_genEnergy", &Jet_genEnergy, &b_Jet_genEnergy);
   fChain->SetBranchAddress("Jet_genEta", &Jet_genEta, &b_Jet_genEta);
   fChain->SetBranchAddress("Jet_genImpactAngle", &Jet_genImpactAngle, &b_Jet_genImpactAngle);
   fChain->SetBranchAddress("Jet_genJetIdx", &Jet_genJetIdx, &b_Jet_genJetIdx);
   fChain->SetBranchAddress("Jet_genJetLlpId", &Jet_genJetLlpId, &b_Jet_genJetLlpId);
   fChain->SetBranchAddress("Jet_genJetLlpRp", &Jet_genJetLlpRp, &b_Jet_genJetLlpRp);
   fChain->SetBranchAddress("Jet_genPhi", &Jet_genPhi, &b_Jet_genPhi);
   fChain->SetBranchAddress("Jet_genPt", &Jet_genPt, &b_Jet_genPt);
   fChain->SetBranchAddress("Jet_genQrkLlpDr", &Jet_genQrkLlpDr, &b_Jet_genQrkLlpDr);
   fChain->SetBranchAddress("Jet_genQrkLlpId", &Jet_genQrkLlpId, &b_Jet_genQrkLlpId);
   fChain->SetBranchAddress("Jet_genQrkLlpRp", &Jet_genQrkLlpRp, &b_Jet_genQrkLlpRp);
   fChain->SetBranchAddress("Jet_genTOF", &Jet_genTOF, &b_Jet_genTOF);
   fChain->SetBranchAddress("Jet_genTime", &Jet_genTime, &b_Jet_genTime);
   fChain->SetBranchAddress("Jet_genTimeLLP", &Jet_genTimeLLP, &b_Jet_genTimeLLP);
   fChain->SetBranchAddress("Jet_idLoose", &Jet_idLoose, &b_Jet_idLoose);
   fChain->SetBranchAddress("Jet_idTight", &Jet_idTight, &b_Jet_idTight);
   fChain->SetBranchAddress("Jet_idTightLepVeto", &Jet_idTightLepVeto, &b_Jet_idTightLepVeto);
   fChain->SetBranchAddress("Jet_passLegacyCoverage", &Jet_passLegacyCoverage, &b_Jet_passLegacyCoverage);
   fChain->SetBranchAddress("Jet_mass", &Jet_mass, &b_Jet_mass);
   fChain->SetBranchAddress("Jet_muEF", &Jet_muEF, &b_Jet_muEF);
   fChain->SetBranchAddress("Jet_muonSubtrDeltaEta", &Jet_muonSubtrDeltaEta, &b_Jet_muonSubtrDeltaEta);
   fChain->SetBranchAddress("Jet_muonSubtrDeltaPhi", &Jet_muonSubtrDeltaPhi, &b_Jet_muonSubtrDeltaPhi);
   fChain->SetBranchAddress("Jet_muonSubtrFactor", &Jet_muonSubtrFactor, &b_Jet_muonSubtrFactor);
   fChain->SetBranchAddress("Jet_muonSubtrRawEta", &Jet_muonSubtrRawEta, &b_Jet_muonSubtrRawEta);
   fChain->SetBranchAddress("Jet_muonSubtrRawPhi", &Jet_muonSubtrRawPhi, &b_Jet_muonSubtrRawPhi);
   fChain->SetBranchAddress("Jet_muonSubtrRawPt", &Jet_muonSubtrRawPt, &b_Jet_muonSubtrRawPt);
   fChain->SetBranchAddress("Jet_neEmEF", &Jet_neEmEF, &b_Jet_neEmEF);
   fChain->SetBranchAddress("Jet_neHEF", &Jet_neHEF, &b_Jet_neHEF);
   fChain->SetBranchAddress("Jet_neHM", &Jet_neHM, &b_Jet_neHM);
   fChain->SetBranchAddress("Jet_egIndxs", &Jet_egIndxs, &b_Jet_egIndxs);
   fChain->SetBranchAddress("Jet_phi", &Jet_phi, &b_Jet_phi);
   fChain->SetBranchAddress("Jet_pt", &Jet_pt, &b_Jet_pt);
   fChain->SetBranchAddress("Jet_puIdDisc", &Jet_puIdDisc, &b_Jet_puIdDisc);
   fChain->SetBranchAddress("Jet_puIdLoose", &Jet_puIdLoose, &b_Jet_puIdLoose);
   fChain->SetBranchAddress("Jet_puIdMedium", &Jet_puIdMedium, &b_Jet_puIdMedium);
   fChain->SetBranchAddress("Jet_puIdTight", &Jet_puIdTight, &b_Jet_puIdTight);
   fChain->SetBranchAddress("Jet_rawFactor", &Jet_rawFactor, &b_Jet_rawFactor);
   fChain->SetBranchAddress("Jet_nConstituents", &Jet_nConstituents, &b_Jet_nConstituents);
   fChain->SetBranchAddress("PuppiJet_area", &PuppiJet_area, &b_PuppiJet_area);
   fChain->SetBranchAddress("PuppiJet_available", &PuppiJet_available, &b_PuppiJet_available);
   fChain->SetBranchAddress("PuppiJet_chEmEF", &PuppiJet_chEmEF, &b_PuppiJet_chEmEF);
   fChain->SetBranchAddress("PuppiJet_chHEF", &PuppiJet_chHEF, &b_PuppiJet_chHEF);
   fChain->SetBranchAddress("PuppiJet_chHM", &PuppiJet_chHM, &b_PuppiJet_chHM);
   fChain->SetBranchAddress("PuppiJet_drRhIds", &PuppiJet_drRhIds, &b_PuppiJet_drRhIds);
   fChain->SetBranchAddress("PuppiJet_energy", &PuppiJet_energy, &b_PuppiJet_energy);
   fChain->SetBranchAddress("PuppiJet_eta", &PuppiJet_eta, &b_PuppiJet_eta);
   fChain->SetBranchAddress("PuppiJet_genJetLlpDr", &PuppiJet_genJetLlpDr, &b_PuppiJet_genJetLlpDr);
   fChain->SetBranchAddress("PuppiJet_genDptMatch", &PuppiJet_genDptMatch, &b_PuppiJet_genDptMatch);
   fChain->SetBranchAddress("PuppiJet_genDrMatch", &PuppiJet_genDrMatch, &b_PuppiJet_genDrMatch);
   fChain->SetBranchAddress("PuppiJet_genEnergy", &PuppiJet_genEnergy, &b_PuppiJet_genEnergy);
   fChain->SetBranchAddress("PuppiJet_genEta", &PuppiJet_genEta, &b_PuppiJet_genEta);
   fChain->SetBranchAddress("PuppiJet_genImpactAngle", &PuppiJet_genImpactAngle, &b_PuppiJet_genImpactAngle);
   fChain->SetBranchAddress("PuppiJet_genJetIdx", &PuppiJet_genJetIdx, &b_PuppiJet_genJetIdx);
   fChain->SetBranchAddress("PuppiJet_genJetLlpId", &PuppiJet_genJetLlpId, &b_PuppiJet_genJetLlpId);
   fChain->SetBranchAddress("PuppiJet_genJetLlpRp", &PuppiJet_genJetLlpRp, &b_PuppiJet_genJetLlpRp);
   fChain->SetBranchAddress("PuppiJet_genPhi", &PuppiJet_genPhi, &b_PuppiJet_genPhi);
   fChain->SetBranchAddress("PuppiJet_genPt", &PuppiJet_genPt, &b_PuppiJet_genPt);
   fChain->SetBranchAddress("PuppiJet_genQrkLlpDr", &PuppiJet_genQrkLlpDr, &b_PuppiJet_genQrkLlpDr);
   fChain->SetBranchAddress("PuppiJet_genQrkLlpId", &PuppiJet_genQrkLlpId, &b_PuppiJet_genQrkLlpId);
   fChain->SetBranchAddress("PuppiJet_genQrkLlpRp", &PuppiJet_genQrkLlpRp, &b_PuppiJet_genQrkLlpRp);
   fChain->SetBranchAddress("PuppiJet_genTOF", &PuppiJet_genTOF, &b_PuppiJet_genTOF);
   fChain->SetBranchAddress("PuppiJet_genTime", &PuppiJet_genTime, &b_PuppiJet_genTime);
   fChain->SetBranchAddress("PuppiJet_genTimeLLP", &PuppiJet_genTimeLLP, &b_PuppiJet_genTimeLLP);
   fChain->SetBranchAddress("PuppiJet_idLoose", &PuppiJet_idLoose, &b_PuppiJet_idLoose);
   fChain->SetBranchAddress("PuppiJet_idTight", &PuppiJet_idTight, &b_PuppiJet_idTight);
   fChain->SetBranchAddress("PuppiJet_idTightLepVeto", &PuppiJet_idTightLepVeto, &b_PuppiJet_idTightLepVeto);
   fChain->SetBranchAddress("PuppiJet_passLegacyCoverage", &PuppiJet_passLegacyCoverage, &b_PuppiJet_passLegacyCoverage);
   fChain->SetBranchAddress("PuppiJet_mass", &PuppiJet_mass, &b_PuppiJet_mass);
   fChain->SetBranchAddress("PuppiJet_muEF", &PuppiJet_muEF, &b_PuppiJet_muEF);
   fChain->SetBranchAddress("PuppiJet_muonSubtrDeltaEta", &PuppiJet_muonSubtrDeltaEta, &b_PuppiJet_muonSubtrDeltaEta);
   fChain->SetBranchAddress("PuppiJet_muonSubtrDeltaPhi", &PuppiJet_muonSubtrDeltaPhi, &b_PuppiJet_muonSubtrDeltaPhi);
   fChain->SetBranchAddress("PuppiJet_muonSubtrFactor", &PuppiJet_muonSubtrFactor, &b_PuppiJet_muonSubtrFactor);
   fChain->SetBranchAddress("PuppiJet_muonSubtrRawEta", &PuppiJet_muonSubtrRawEta, &b_PuppiJet_muonSubtrRawEta);
   fChain->SetBranchAddress("PuppiJet_muonSubtrRawPhi", &PuppiJet_muonSubtrRawPhi, &b_PuppiJet_muonSubtrRawPhi);
   fChain->SetBranchAddress("PuppiJet_muonSubtrRawPt", &PuppiJet_muonSubtrRawPt, &b_PuppiJet_muonSubtrRawPt);
   fChain->SetBranchAddress("PuppiJet_neEmEF", &PuppiJet_neEmEF, &b_PuppiJet_neEmEF);
   fChain->SetBranchAddress("PuppiJet_neHEF", &PuppiJet_neHEF, &b_PuppiJet_neHEF);
   fChain->SetBranchAddress("PuppiJet_neHM", &PuppiJet_neHM, &b_PuppiJet_neHM);
   fChain->SetBranchAddress("PuppiJet_egIndxs", &PuppiJet_egIndxs, &b_PuppiJet_egIndxs);
   fChain->SetBranchAddress("PuppiJet_phi", &PuppiJet_phi, &b_PuppiJet_phi);
   fChain->SetBranchAddress("PuppiJet_pt", &PuppiJet_pt, &b_PuppiJet_pt);
   fChain->SetBranchAddress("PuppiJet_puIdBitmap", &PuppiJet_puIdBitmap, &b_PuppiJet_puIdBitmap);
   fChain->SetBranchAddress("PuppiJet_puIdDisc", &PuppiJet_puIdDisc, &b_PuppiJet_puIdDisc);
   fChain->SetBranchAddress("PuppiJet_puIdLoose", &PuppiJet_puIdLoose, &b_PuppiJet_puIdLoose);
   fChain->SetBranchAddress("PuppiJet_puIdMedium", &PuppiJet_puIdMedium, &b_PuppiJet_puIdMedium);
   fChain->SetBranchAddress("PuppiJet_puIdTight", &PuppiJet_puIdTight, &b_PuppiJet_puIdTight);
   fChain->SetBranchAddress("PuppiJet_rawFactor", &PuppiJet_rawFactor, &b_PuppiJet_rawFactor);
   fChain->SetBranchAddress("PuppiJet_nConstituents", &PuppiJet_nConstituents, &b_PuppiJet_nConstituents);
   fChain->SetBranchAddress("Muon_energy", &Muon_energy, &b_Muon_energy);
   fChain->SetBranchAddress("Muon_eta", &Muon_eta, &b_Muon_eta);
   fChain->SetBranchAddress("Muon_genIdx", &Muon_genIdx, &b_Muon_genIdx);
   fChain->SetBranchAddress("Muon_genSigWZId", &Muon_genSigWZId, &b_Muon_genSigWZId);
   fChain->SetBranchAddress("Muon_genSigXMomId", &Muon_genSigXMomId, &b_Muon_genSigXMomId);
   fChain->SetBranchAddress("Muon_isPromptMuon", &Muon_isPromptMuon, &b_Muon_isPromptMuon);
   fChain->SetBranchAddress("Muon_phi", &Muon_phi, &b_Muon_phi);
   fChain->SetBranchAddress("Muon_pt", &Muon_pt, &b_Muon_pt);
   fChain->SetBranchAddress("Muon_px", &Muon_px, &b_Muon_px);
   fChain->SetBranchAddress("Muon_py", &Muon_py, &b_Muon_py);
   fChain->SetBranchAddress("Muon_pz", &Muon_pz, &b_Muon_pz);
   fChain->SetBranchAddress("Muon_hasGenMatch", &Muon_hasGenMatch, &b_Muon_hasGenMatch);
   fChain->SetBranchAddress("Muon_isGlobalMuon", &Muon_isGlobalMuon, &b_Muon_isGlobalMuon);
   fChain->SetBranchAddress("Muon_isLWZP", &Muon_isLWZP, &b_Muon_isLWZP);
   fChain->SetBranchAddress("Muon_isPFMuon", &Muon_isPFMuon, &b_Muon_isPFMuon);
   fChain->SetBranchAddress("Muon_isStandAloneMuon", &Muon_isStandAloneMuon, &b_Muon_isStandAloneMuon);
   fChain->SetBranchAddress("Muon_isTrackerMuon", &Muon_isTrackerMuon, &b_Muon_isTrackerMuon);
   fChain->SetBranchAddress("Muon_isLoose", &Muon_isLoose, &b_Muon_isLoose);
   fChain->SetBranchAddress("Muon_isMedium", &Muon_isMedium, &b_Muon_isMedium);
   fChain->SetBranchAddress("Muon_nGenMatch", &Muon_nGenMatch, &b_Muon_nGenMatch);
   fChain->SetBranchAddress("Muon_nMuons", &Muon_nMuons, &b_Muon_nMuons);
   fChain->SetBranchAddress("Muon_nPrompt", &Muon_nPrompt, &b_Muon_nPrompt);
   fChain->SetBranchAddress("Muon_nSelMuons", &Muon_nSelMuons, &b_Muon_nSelMuons);
   fChain->SetBranchAddress("Muon_nSVMatched", &Muon_nSVMatched, &b_Muon_nSVMatched);
   fChain->SetBranchAddress("Muon_passPrompt", &Muon_passPrompt, &b_Muon_passPrompt);
   fChain->SetBranchAddress("Muon_hasSVMatch", &Muon_hasSVMatch, &b_Muon_hasSVMatch);
   fChain->SetBranchAddress("Muon_isTight", &Muon_isTight, &b_Muon_isTight);
   fChain->SetBranchAddress("Met_CPt", &Met_CPt, &b_Met_CPt);
   fChain->SetBranchAddress("Met_Cpx", &Met_Cpx, &b_Met_Cpx);
   fChain->SetBranchAddress("Met_Cpy", &Met_Cpy, &b_Met_Cpy);
   fChain->SetBranchAddress("Met_CsumEt", &Met_CsumEt, &b_Met_CsumEt);
   fChain->SetBranchAddress("Met_phi", &Met_phi, &b_Met_phi);
   fChain->SetBranchAddress("Met_pt", &Met_pt, &b_Met_pt);
   fChain->SetBranchAddress("Met_puppiRawAvailable", &Met_puppiRawAvailable, &b_Met_puppiRawAvailable);
   fChain->SetBranchAddress("Met_puppiRawPhi", &Met_puppiRawPhi, &b_Met_puppiRawPhi);
   fChain->SetBranchAddress("Met_puppiRawPt", &Met_puppiRawPt, &b_Met_puppiRawPt);
   fChain->SetBranchAddress("Met_puppiRawSumEt", &Met_puppiRawSumEt, &b_Met_puppiRawSumEt);
   fChain->SetBranchAddress("Met_px", &Met_px, &b_Met_px);
   fChain->SetBranchAddress("Met_py", &Met_py, &b_Met_py);
   fChain->SetBranchAddress("Met_rawAvailable", &Met_rawAvailable, &b_Met_rawAvailable);
   fChain->SetBranchAddress("Met_rawPhi", &Met_rawPhi, &b_Met_rawPhi);
   fChain->SetBranchAddress("Met_rawPt", &Met_rawPt, &b_Met_rawPt);
   fChain->SetBranchAddress("Met_rawSumEt", &Met_rawSumEt, &b_Met_rawSumEt);
   fChain->SetBranchAddress("Met_sumEt", &Met_sumEt, &b_Met_sumEt);
   fChain->SetBranchAddress("Photon_ecalRHSumEtConeDR04", &Photon_ecalRHSumEtConeDR04, &b_Photon_ecalRHSumEtConeDR04);
   fChain->SetBranchAddress("Photon_energy", &Photon_energy, &b_Photon_energy);
   fChain->SetBranchAddress("Photon_energyErr", &Photon_energyErr, &b_Photon_energyErr);
   fChain->SetBranchAddress("Photon_eta", &Photon_eta, &b_Photon_eta);
   fChain->SetBranchAddress("Photon_excluded", &Photon_excluded, &b_Photon_excluded);
   fChain->SetBranchAddress("Photon_genIdx", &Photon_genIdx, &b_Photon_genIdx);
   fChain->SetBranchAddress("Photon_genSigXMomId", &Photon_genSigXMomId, &b_Photon_genSigXMomId);
   fChain->SetBranchAddress("Photon_hadOverEM", &Photon_hadOverEM, &b_Photon_hadOverEM);
   fChain->SetBranchAddress("Photon_hadTowOverEM", &Photon_hadTowOverEM, &b_Photon_hadTowOverEM);
   fChain->SetBranchAddress("Photon_hcalTowerSumEtBcConeDR04", &Photon_hcalTowerSumEtBcConeDR04, &b_Photon_hcalTowerSumEtBcConeDR04);
   fChain->SetBranchAddress("Photon_hcalTowerSumEtConeDR04", &Photon_hcalTowerSumEtConeDR04, &b_Photon_hcalTowerSumEtConeDR04);
   fChain->SetBranchAddress("Photon_isOot", &Photon_isOot, &b_Photon_isOot);
   fChain->SetBranchAddress("Photon_nTrkHollowConeDR04", &Photon_nTrkHollowConeDR04, &b_Photon_nTrkHollowConeDR04);
   fChain->SetBranchAddress("Photon_nTrkSolidConeDR04", &Photon_nTrkSolidConeDR04, &b_Photon_nTrkSolidConeDR04);
   fChain->SetBranchAddress("Photon_cutBasedLoose", &Photon_cutBasedLoose, &b_Photon_cutBasedLoose);
   fChain->SetBranchAddress("Photon_cutBasedMedium", &Photon_cutBasedMedium, &b_Photon_cutBasedMedium);
   fChain->SetBranchAddress("Photon_cutBasedTight", &Photon_cutBasedTight, &b_Photon_cutBasedTight);
   fChain->SetBranchAddress("Photon_mvaID_WP80", &Photon_mvaID_WP80, &b_Photon_mvaID_WP80);
   fChain->SetBranchAddress("Photon_mvaID_WP90", &Photon_mvaID_WP90, &b_Photon_mvaID_WP90);
   fChain->SetBranchAddress("Photon_phi", &Photon_phi, &b_Photon_phi);
   fChain->SetBranchAddress("Photon_pt", &Photon_pt, &b_Photon_pt);
   fChain->SetBranchAddress("Photon_px", &Photon_px, &b_Photon_px);
   fChain->SetBranchAddress("Photon_py", &Photon_py, &b_Photon_py);
   fChain->SetBranchAddress("Photon_pz", &Photon_pz, &b_Photon_pz);
   fChain->SetBranchAddress("Photon_r9", &Photon_r9, &b_Photon_r9);
   fChain->SetBranchAddress("Photon_s4", &Photon_s4, &b_Photon_s4);
   fChain->SetBranchAddress("Photon_seedTOFTime", &Photon_seedTOFTime, &b_Photon_seedTOFTime);
   fChain->SetBranchAddress("Photon_SigmaIEtaIEta", &Photon_SigmaIEtaIEta, &b_Photon_SigmaIEtaIEta);
   fChain->SetBranchAddress("Photon_trkSumPtHollowConeDR03", &Photon_trkSumPtHollowConeDR03, &b_Photon_trkSumPtHollowConeDR03);
   fChain->SetBranchAddress("Photon_trkSumPtHollowConeDR04", &Photon_trkSumPtHollowConeDR04, &b_Photon_trkSumPtHollowConeDR04);
   fChain->SetBranchAddress("Photon_trkSumPtSolidConeDR04", &Photon_trkSumPtSolidConeDR04, &b_Photon_trkSumPtSolidConeDR04);
   fChain->SetBranchAddress("Photon_ecalPFClusterIso", &Photon_ecalPFClusterIso, &b_Photon_ecalPFClusterIso);
   fChain->SetBranchAddress("Photon_electronVeto", &Photon_electronVeto, &b_Photon_electronVeto);
   fChain->SetBranchAddress("hasConversionTracks", &hasConversionTracks, &b_hasConversionTracks);
   fChain->SetBranchAddress("Photon_pixelSeed", &Photon_pixelSeed, &b_Photon_pixelSeed);
   fChain->SetBranchAddress("Photon_hcalPFClusterIso", &Photon_hcalPFClusterIso, &b_Photon_hcalPFClusterIso);
   fChain->SetBranchAddress("Photon_Hoe_PUcorr", &Photon_Hoe_PUcorr, &b_Photon_Hoe_PUcorr);
   fChain->SetBranchAddress("Photon_nPhoton", &Photon_nPhoton, &b_Photon_nPhoton);
   fChain->SetBranchAddress("Photon_isSelect", &Photon_isSelect, &b_Photon_isSelect);
   fChain->SetBranchAddress("Photon_pfChargedIso", &Photon_pfChargedIso, &b_Photon_pfChargedIso);
   fChain->SetBranchAddress("Photon_pfChargedIsoPFPV", &Photon_pfChargedIsoPFPV, &b_Photon_pfChargedIsoPFPV);
   fChain->SetBranchAddress("Photon_pfChargedIsoWorstVtx", &Photon_pfChargedIsoWorstVtx, &b_Photon_pfChargedIsoWorstVtx);
   fChain->SetBranchAddress("Photon_pfPhoIso03", &Photon_pfPhoIso03, &b_Photon_pfPhoIso03);
   fChain->SetBranchAddress("pfRelIso03_all_quadratic", &pfRelIso03_all_quadratic, &b_pfRelIso03_all_quadratic);
   fChain->SetBranchAddress("pfRelIso03_chg_quadratic", &pfRelIso03_chg_quadratic, &b_pfRelIso03_chg_quadratic);
   fChain->SetBranchAddress("Photon_scIndex", &Photon_scIndex, &b_Photon_scIndex);
   fChain->SetBranchAddress("Photon_sieie", &Photon_sieie, &b_Photon_sieie);
   fChain->SetBranchAddress("Photon_sieip", &Photon_sieip, &b_Photon_sieip);
   fChain->SetBranchAddress("Photon_sipip", &Photon_sipip, &b_Photon_sipip);
   fChain->SetBranchAddress("Track_absIso", &Track_absIso, &b_Track_absIso);
   fChain->SetBranchAddress("Track_charge", &Track_charge, &b_Track_charge);
   fChain->SetBranchAddress("Track_chi2", &Track_chi2, &b_Track_chi2);
   fChain->SetBranchAddress("Track_dxy", &Track_dxy, &b_Track_dxy);
   fChain->SetBranchAddress("Track_ecalDetIds", &Track_ecalDetIds, &b_Track_ecalDetIds);
   fChain->SetBranchAddress("Track_eta", &Track_eta, &b_Track_eta);
   fChain->SetBranchAddress("Track_etaError", &Track_etaError, &b_Track_etaError);
   fChain->SetBranchAddress("Track_hcalDetIds", &Track_hcalDetIds, &b_Track_hcalDetIds);
   fChain->SetBranchAddress("Track_ip2D", &Track_ip2D, &b_Track_ip2D);
   fChain->SetBranchAddress("Track_ip3D", &Track_ip3D, &b_Track_ip3D);
   fChain->SetBranchAddress("Track_isGenTrack", &Track_isGenTrack, &b_Track_isGenTrack);
   fChain->SetBranchAddress("Track_lambda", &Track_lambda, &b_Track_lambda);
   fChain->SetBranchAddress("Track_miniRelIso", &Track_miniRelIso, &b_Track_miniRelIso);
   fChain->SetBranchAddress("Track_pdgId", &Track_pdgId, &b_Track_pdgId);
   fChain->SetBranchAddress("Track_mrelisolep", &Track_mrelisolep, &b_Track_mrelisolep);
   fChain->SetBranchAddress("Track_nIsoTracks", &Track_nIsoTracks, &b_Track_nIsoTracks);
   fChain->SetBranchAddress("Track_nLostHits", &Track_nLostHits, &b_Track_nLostHits);
   fChain->SetBranchAddress("Track_nValidHits", &Track_nValidHits, &b_Track_nValidHits);
   fChain->SetBranchAddress("Track_ndof", &Track_ndof, &b_Track_ndof);
   fChain->SetBranchAddress("Track_normalizedChi2", &Track_normalizedChi2, &b_Track_normalizedChi2);
   fChain->SetBranchAddress("Track_p", &Track_p, &b_Track_p);
   fChain->SetBranchAddress("Track_pathLength", &Track_pathLength, &b_Track_pathLength);
   fChain->SetBranchAddress("Track_phi", &Track_phi, &b_Track_phi);
   fChain->SetBranchAddress("Track_phiError", &Track_phiError, &b_Track_phiError);
   fChain->SetBranchAddress("Track_pt", &Track_pt, &b_Track_pt);
   fChain->SetBranchAddress("Track_ptError", &Track_ptError, &b_Track_ptError);
   fChain->SetBranchAddress("Track_px", &Track_px, &b_Track_px);
   fChain->SetBranchAddress("Track_py", &Track_py, &b_Track_py);
   fChain->SetBranchAddress("Track_pz", &Track_pz, &b_Track_pz);
   fChain->SetBranchAddress("Track_qoverp", &Track_qoverp, &b_Track_qoverp);
   fChain->SetBranchAddress("Track_qualityMask", &Track_qualityMask, &b_Track_qualityMask);
   fChain->SetBranchAddress("Track_relIso", &Track_relIso, &b_Track_relIso);
   fChain->SetBranchAddress("Track_relisolep", &Track_relisolep, &b_Track_relisolep);
   fChain->SetBranchAddress("Track_scIndexs", &Track_scIndexs, &b_Track_scIndexs);
   fChain->SetBranchAddress("Track_sip2D", &Track_sip2D, &b_Track_sip2D);
   fChain->SetBranchAddress("Track_sip3D", &Track_sip3D, &b_Track_sip3D);
   fChain->SetBranchAddress("Track_theta", &Track_theta, &b_Track_theta);
   fChain->SetBranchAddress("Track_vx", &Track_vx, &b_Track_vx);
   fChain->SetBranchAddress("Track_vy", &Track_vy, &b_Track_vy);
   fChain->SetBranchAddress("Track_vz", &Track_vz, &b_Track_vz);
   Notify();
}

Bool_t LoopingInterfaceSMS::Notify()
{
   // The Notify() function is called when a new file is opened. This
   // can be either for a new TTree in a TChain or when when a new TTree
   // is started when using PROOF. It is normally not necessary to make changes
   // to the generated code, but the routine can be extended by the
   // user if needed. The return value is currently not used.

   return kTRUE;
}

void LoopingInterfaceSMS::Show(Long64_t entry)
{
// Print contents of entry.
// If entry is not specified, print current entry
   if (!fChain) return;
   fChain->Show(entry);
}
Int_t LoopingInterfaceSMS::Cut(Long64_t entry)
{
// This function may be called from Loop.
// returns  1 if entry is accepted.
// returns -1 otherwise.
   return 1;
}
#endif // #ifdef LoopingInterfaceSMS_cxx
