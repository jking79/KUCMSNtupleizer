//#include "LoopingInterface.h"
#include "LoopingInterface2.h"
#include "LoopingInterfaceSMS.h"
#include "JEC_Helper.h"


int main() {

	//toggle between MC and data test runs
	bool isData=true;
	//bool isData=false;

	//if its MC, do systematics and stuff
	if(!isData){
		TFile *f = TFile::Open("SMS_2300_1300_1000_0p5/merged.root");
		TTree *tree = (TTree*)f->Get("tree/llpgtree");
		LoopingInterfaceSMS t(tree);
		std::string year = "2022Pre";
		std::string era = "";
		JEC_Helper jechelper( isData, year, era );

		Long64_t nentries = t.fChain->GetEntriesFast();

    	Long64_t nbytes = 0, nb = 0;
    	for (Long64_t jentry=0; jentry<nentries;jentry++) {
       		Long64_t ientry = t.LoadTree(jentry);
       		if (ientry < 0) break;
       		nb = t.fChain->GetEntry(jentry);   nbytes += nb;
			//   for run3 load puppi, for run2 load chs
			jechelper.LoadEvent( t.PuppiJet_pt, t.PuppiJet_eta, t.PuppiJet_phi, t.PuppiJet_energy, t.PuppiJet_area, t.PuppiJet_rawFactor, t.PuppiJet_muonSubtrFactor, t.PuppiJet_neEmEF, t.PuppiJet_chEmEF, t.PuppiJet_idTight, t.PuppiJet_idTightLepVeto ,t.Met_puppiRawPt, t.Met_puppiRawPhi, t.Evt_fixedGridRhoFastjetAll, year, era, t.Evt_run, t.Evt_event, t.PuppiJet_genJetIdx, t.PuppiJet_genPt, t.PuppiJet_genEta, t.PuppiJet_genPhi );

    	}

      	jechelper.outfile->Write();
      	jechelper.outfile->Close();
	
		return 0;
	}//end MC conditional
	
    // Open the ROOT file containing the tree
	TFile *f = TFile::Open("Data2024TestFile/kucmsntuple_localtest_2024_JetMet_jesjer.root");
	TTree *tree = (TTree*)f->Get("tree/llpgtree");

    // Instantiate MyClass with the tree pointer
    //LoopingInterface t(tree);
	LoopingInterface2 t(tree);
   // bool isData=true;
    std::string year = "2024";
    std::string era = "Era2024All";

    JEC_Helper jechelper( isData, year, era );
    
    // Loop at this scope to make compile easier
    if (t.fChain == 0) return 0;
    double FakeRho = 39.18;//mean pulled from tutorial nano file 
    Long64_t nentries = t.fChain->GetEntriesFast();

    Long64_t nbytes = 0, nb = 0;
    for (Long64_t jentry=0; jentry<nentries;jentry++) {
       Long64_t ientry = t.LoadTree(jentry);
       if (ientry < 0) break;
       nb = t.fChain->GetEntry(jentry);   nbytes += nb;
      
 
       //init fake raw factors
       //std::vector<float> FakeRawFactors( t.Jet_pt->size(), 0.1 );
	  // std::vector<float> FakeSubtFactor( t.Jet_pt->size(), 0.01);
	//   for run3 load puppi, for run2 load chs
 		jechelper.LoadEvent( t.PuppiJet_pt, t.PuppiJet_eta, t.PuppiJet_phi, t.PuppiJet_energy, t.PuppiJet_area, t.PuppiJet_rawFactor, t.PuppiJet_muonSubtrFactor, t.PuppiJet_neEmEF, t.PuppiJet_chEmEF, t.PuppiJet_idTight, t.PuppiJet_idTightLepVeto ,t.Met_puppiRawPt, t.Met_puppiRawPhi, t.Evt_fixedGridRhoFastjetAll, year, era, t.Evt_run, t.Evt_event ); 
	}
		
	  jechelper.outfile->Write();
	  jechelper.outfile->Close();
      return 0;
}
