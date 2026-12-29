
#include "JEC_Helper.h"

// Base Reader and Application
#include "./JecConfigReader.cpp"
#include "./JecApplication.cpp"
#include "./JvmConfigReader.cpp"
#include "./JvmApplication.cpp"



JEC_Helper::JEC_Helper(bool isData, std::string year, std::string era, 
			std::string ak4path, 
			std::string ak8path, 
			std::string jerpath, 
			std::string jvmpath){

	_isData = isData;
	_year = year;
	//set up the config readers
	JecConfigReader::ConfigPaths cfgPaths{};
    cfgPaths.ak4 = ak4path;
    cfgPaths.ak8 = ak8path;
    JecConfigReader::JecConfig::setDefaultPaths(cfgPaths);
    JecConfigReader::JecConfig::setDefaultJerSmearPath(jerpath);
    // Now construct/get the singleton with the updated defaults
    _cfg = &JecConfigReader::JecConfig::defaultInstance();
    	
	JvmConfigReader::JvmConfig::setDefaultConfigPath(jvmpath);
	auto jvm = JvmConfigReader::JvmConfig::defaultInstance().getJvmForYear(year);
   	_jvmChecker = new JvmApplication::VetoChecker(jvm.ref, jvm.key);

	if (jvm.use) {
		std::cout<<"jvm config found\n";
        _jvmChecker->setJvm(jvm.ref, jvm.key);
    } else {
        std::cout << "[JvmAppliedEventFilter] No JVM entry for year \"" << year
                  << "\" in config \"" << jvmpath
                  << "\". Filter will not veto any events.\n";
    }

	//vibe coded systematics garbage JES
	const auto jesUncSets = _cfg->getJesUncSetsMcAK4Ref(year);
	const std::string targetSource = "AbsoluteStat"; // Or pass dynamically

	auto findRef = [&](const std::map<std::string, correction::Correction::Ref>& m)
  		-> std::optional<correction::Correction::Ref>
	{
  		const std::string token = "_" + targetSource + "_";
  		for (const auto& [key, ref] : m) {
    		if (key.find(token) != std::string::npos || key == targetSource) {
      		return ref;
    		}
  		}
  	return std::nullopt;
	};

	// Search priority: total -> reduced -> full
	jesSystRef_ = findRef(jesUncSets.total);
	if (!jesSystRef_) jesSystRef_ = findRef(jesUncSets.reduced);
	if (!jesSystRef_) jesSystRef_ = findRef(jesUncSets.full);

	if (!jesSystRef_) {
  		std::cout << "[JecAppliedJetProducer] Warning: JES syst name '" << targetSource
            << "' not found in any uncertainty set for year " << year << "\n";
  	// Optional: dump available keys to verify what _cfg loaded
  		for (const auto& [k, _] : jesUncSets.reduced) std::cout << "  [reduced] " << k << "\n";
  		for (const auto& [k, _] : jesUncSets.full)    std::cout << "  [full] "    << k << "\n";
	}	


	//_jesSystRef = &jesSystRef_
  
	
	if(plot){
		double maxJetPt = 500.0;
		double maxJetE = 500.0;
		double maxMetPt = 500.0;
		int nbins = 25;
		outfile = new TFile("outfile.root", "RECREATE");
		
		hpt_nom = new TH1D("h_nompt", "Jet p_{T};p_{T} [GeV];Events", nbins, 0.0, maxJetPt);
		hJES_pt = new TH1D("h_jespt", "Jet p_{T};p_{T} [GeV];Events", nbins, 0.0, maxJetPt);
		henergy_nom = new TH1D("h_nomE", "Jet E;E [GeV];Events", nbins, 0.0, maxJetE);
    	hJES_energy = new TH1D("h_jesE", "Jet E;E [GeV];Events", nbins, 0.0, maxJetE);
	
		nominalMetPt = new TH1D("h_nommetpt", "Met p_{T};p_{T} [GeV];Events", nbins, 0.0, maxMetPt);
		corrMetPt = new TH1D("h_corrmetpt", "Met p_{T};p_{T} [GeV];Events", nbins, 0.0, maxMetPt);
		nominalMetPhi = new TH1D("h_nommetphi", "Met #phi;#phi ;Events", nbins, -3.14, 3.14);
		corrMetPhi = new TH1D("h_corrmetphi", "Met #phi;#phi ;Events", nbins, -3.14, 3.14);

		preJVM = new TH2D("h_jet_eta_phi_preJVM", "Jet #eta-#phi Map;#eta;#phi [rad]",50, -2.5, 2.5, 50, -3.14, 3.14);
    	postJVM = new TH2D("h_jet_eta_phi_postJVM", "Jet #eta-#phi Map;#eta;#phi [rad]",50, -2.5, 2.5, 50, -3.14, 3.14);


		hJER_energy_nominal = new TH1D("h_jernom_E", "Jet E;E [GeV];Events", nbins, 0.0, maxJetE);
		hJER_pt_nominal = new TH1D("h_jernom_pt", "Jet p_{T};p_{T} [GeV];Events", nbins, 0.0, maxJetPt);

		hJES_pt_Up = new TH1D("h_jesup_pt", "Jet p_{T};p_{T} [GeV];Events", nbins, 0.0, maxJetPt);
		hJES_pt_Down = new TH1D("h_jesdown_pt", "Jet p_{T};p_{T} [GeV];Events", nbins, 0.0, maxJetPt);
		hJES_energy_Up = new TH1D("h_jesup_energy", "Jet E;E [GeV];Events", nbins, 0.0, maxJetE);
		hJES_energy_Down = new TH1D("h_jesdown_energy", "Jet E;E [GeV];Events", nbins, 0.0, maxJetE);

		hJER_pt_Up = new TH1D("h_jerup_pt", "Jet p_{T};p_{T} [GeV];Events", nbins, 0.0, maxJetPt);
		hJER_pt_Down = new TH1D("h_jerdown_pt", "Jet p_{T};p_{T} [GeV];Events", nbins, 0.0, maxJetPt);
		hJER_energy_Up = new TH1D("h_jerup_energy", "Jet E;E [GeV];Events", nbins, 0.0, maxJetE);
		hJER_energy_Down = new TH1D("h_jerdown_energy", "Jet E;E [GeV];Events", nbins, 0.0, maxJetE);

		hJES_MetPt_Up  = new TH1D("h_jesup_met_pt", "Met p_{T};p_{T} [GeV];Events", nbins, 0.0, maxMetPt);
		hJES_MetPt_Down = new TH1D("h_jesdown_met_pt", "Met p_{T};p_{T} [GeV];Events", nbins, 0.0, maxMetPt);
		hJES_MetPhi_Up  = new TH1D("h_jesup_met_phi", "Met #phi;#phi ;Events", nbins, -3.14, 3.14);
		hJES_MetPhi_Down = new TH1D("h_jesdown_met_phi", "Met #phi;#phi ;Events", nbins, -3.14, 3.14);

		hJER_MetPt_Up = new TH1D("h_jerup_met_pt", "Met p_{T};p_{T} [GeV];Events", nbins, 0.0, maxMetPt);
		hJER_MetPt_Down = new TH1D("h_jerdown_met_pt", "Met p_{T};p_{T} [GeV];Events", nbins, 0.0, maxMetPt);
		hJER_MetPhi_Up = new TH1D("h_jerup_met_phi", "Met #phi;#phi ;Events", nbins, -3.14, 3.14);
		hJER_MetPhi_Down = new TH1D("h_jerdown_met_phi", "Met #phi;#phi ;Events", nbins, -3.14, 3.14);

		hJER_pt_variation = new TH2D("h_jer_variation", "Jet systematic envelope fraction;Jet p_{T} [GeV]; up-down/nom",50, 0.0, maxJetPt, 50, 0.,0.05);
		hJER_MetPt_variation = new TH2D("h_jer_metpt_variation", "MET pt systematic envelope fraction;MET p_{T} [GeV]; up-down/nom",50, 0.0, maxMetPt, 50, 0.,0.05);
		hJER_MetPhi_variation  = new TH1D("h_jer_metphi_variation", "Met #phi;up-down/nom ;Events", nbins, 0.0, 0.20);

	
		
	}

}
void JEC_Helper::LoadEvent( std::vector<float>* ptVec,
                        std::vector<float>* etaVec,
                        std::vector<float>* phiVec,
						std::vector<float>* energyVec,
                        std::vector<float>* areaVec,
                        std::vector<float>* rawFactorVec,
						std::vector<float>* muonSubtrVec,
                        std::vector<float>* chargedEMFracVec,
                        std::vector<float>* neutralEMFracVec,
						std::vector<int>* tightIdVec,
                        std::vector<int>* tightLepVetoVec,
                        float rawMetPt,
                        float rawMetPhi,
                        float rho,
                        std::string year,
                        std::string era,
                        float runNum,
						int eventNum,
                        std::vector<int>* genJetIdx,
                        std::vector<float>* genJetPt,
                        std::vector<float>* genJetEta,
                        std::vector<float>* genJetPhi){

	//clear out class objects
	JES_pt.clear();
	JES_energy.clear();
	JER_pt.clear();
	JER_energy.clear();

	JES_pt_Up.clear();
	JES_energy_Up.clear();
	JES_pt_Down.clear();
	JES_energy_Down.clear();

	JER_pt_Up.clear();
	JER_energy_Up.clear();
	JER_pt_Down.clear();
	JER_energy_Down.clear();



	JEC_MET_pt=0.;
    JEC_MET_phi=0.;

	JES_MET_pt_Up=0.;
	JES_MET_pt_Down=0.;

	JES_MET_phi_Up=0.;
	JES_MET_phi_Down=0.;

	JER_MET_pt_Up=0.;
	JER_MET_pt_Down=0.;

	JER_MET_phi_Up=0.;
	JER_MET_phi_Down=0.;


	// 1) Type-1 MET (AK4 path)	
	applyMET( ptVec, etaVec, phiVec, areaVec, rawFactorVec, muonSubtrVec, chargedEMFracVec, neutralEMFracVec, rawMetPt, rawMetPhi, rho, year, era, runNum,  eventNum, genJetIdx, genJetPt, genJetEta, genJetPhi);

	// 2) JES nominal (Data + MC) + JES systematics if MC -> function launches JER if MC
	applyJES( ptVec, etaVec, phiVec, energyVec, areaVec, rawFactorVec, rho, year, era, runNum, eventNum, genJetIdx, genJetPt, genJetEta, genJetPhi );	

	// 3) Jet Veto Map at the end (Data + MC)
	filterEvents( ptVec, etaVec, phiVec, chargedEMFracVec, neutralEMFracVec, tightIdVec, tightLepVetoVec );
	
	if(print2)
	std::cout<<"JVM report nVeto="<<nVeto<<" Events Processed="<< nEvent<< " Efficiency="<< 1. - double(nVeto)/nEvent << "\n";

}
void JEC_Helper::applyJES( std::vector<float>* ptVec,
                        std::vector<float>* etaVec,
                        std::vector<float>* phiVec,
						std::vector<float>* energyVec,
                        std::vector<float>* areaVec,
                        std::vector<float>* rawFactorVec,
                        float rho,
	       				std::string year,
						std::string era,
						float runNum,
						int eventNum,
						std::vector<int>* genJetIdx,
						std::vector<float>* genJetPt,
						std::vector<float>* genJetEta,
						std::vector<float>* genJetPhi){

 	auto apAK4 = _isData
            ? JecApplication::Applier::DataAK4(*_cfg, _year, era, print, runNum)
            : JecApplication::Applier::McAK4(*_cfg, _year, print);

	if(print2){
		std::cout<<"Processing Event:\n";
		std::cout<< "rho="<< rho <<", year="<< year <<", era="<< era <<", run="<< runNum <<"\n";
	}

	JES_pt = (*ptVec); //copy jet pt for modification
   	JES_energy = (*energyVec);

	JER_pt = (*ptVec);
	JER_energy = (*energyVec);

	if(syst){
		JES_pt_Up = (*ptVec);
        JES_energy_Up = (*energyVec);
        JES_pt_Down = (*ptVec);
        JES_energy_Down = (*energyVec);
		JER_pt_Up = (*ptVec);
   		JER_energy_Up = (*energyVec);
   		JER_pt_Down = (*ptVec);
    	JER_energy_Down = (*energyVec);
	}

	//the big jet loop
	for (size_t i = 0; i < ptVec->size(); ++i) {
 	        float pt  = (*ptVec)[i];   // Or ptVec->at(i)
        	float eta = (*etaVec)[i];
        	float phi = (*phiVec)[i];
			float energy = (*energyVec)[i];
			float area = (*areaVec)[i];
			float rawFactor = (*rawFactorVec)[i];
			JecApplication::JesInputs j{ double(pt), double(eta), double(phi), double(area), double(rho), double(rawFactor) };
			const double s = apAK4.jesFactorNominal(j);
			JES_pt[i] *= s;
			JES_energy[i] *=s;
			
			if(print2)//print JES nominal info
        	std::cout << "Index " << i << ": pt=" << pt << ", eta=" << eta << ", phi="<< phi << ", energy="<< energy << ", area="<< area <<", rawFactor="<< rawFactor << ", corrected pt="<< JES_pt[i] << ", corrected E=" << JES_energy[i] << "\n";

			if(plot){ //make nominal correction plots
				hpt_nom->Fill(pt);
        		hJES_pt->Fill(JES_pt[i]);
				henergy_nom->Fill(energy);
        		hJES_energy->Fill(JES_energy[i]);
			}
			double jesSystFactor_Up = 1.0;
			double jesSystFactor_Down = 1.0;
			if(syst && !_isData){//do JES systematics
      			jesSystFactor_Up = JecApplication::Applier::jesComponentSyst(*jesSystRef_, "Up", eta, JES_pt[i], print);
				jesSystFactor_Down = JecApplication::Applier::jesComponentSyst(*jesSystRef_, "Down", eta, JES_pt[i], print);
				JES_pt_Up[i] *= jesSystFactor_Up;
				JES_energy_Up[i] *= jesSystFactor_Up;
				JES_pt_Down[i] *= jesSystFactor_Down;
				JES_energy_Down[i] *= jesSystFactor_Down;
      			if(print2)
					std::cout<<"JES Systematics: ptUp="<<JES_pt_Up[i]<<", energyUp="<<JES_energy_Up[i]<< ", ptDown="<< JES_pt_Down[i]<< ", energyDown="<<JES_energy_Down[i]<<"\n";
    		}


			//proceed to JER if MC, do everything here so we loop jets only once
			if( !_isData){
				//first do nominal JER
				  // State after JES (and optional JES syst)
		    	JecApplication::JesInputs jAfter{ JES_pt[i], eta, phi, area, rho, 0.0 };
				JecApplication::JesInputs jAfterUp{ JES_pt_Up[i], eta, phi, area, rho, 0.0};
				JecApplication::JesInputs jAfterDown{ JES_pt_Down[i], eta, phi, area, rho, 0.0};

      			// Gen-matching if available	
				JecApplication::JerInputs jin{};
        		jin.event = eventNum;
        		jin.rho   = rho;
        		jin.maxDr = 0.2;

        		const int genIdx = (*genJetIdx)[i];
        		if (genIdx > -1 && static_cast<UInt_t>(genIdx) < genJetIdx->size()) {
            		jin.hasGen = true;
            		jin.genPt  = (*genJetPt)[genIdx];
            		jin.genEta = (*genJetEta)[genIdx];
            		jin.genPhi = (*genJetPhi)[genIdx];
        		}
      	
				JecApplication::SystematicOptions opts_nom{};
    			opts_nom.jerVar     = "nom";      // "nom"/"up"/"down"	
				const double sJer = apAK4.jerFactor(jAfter, jin, opts_nom);
				JER_pt[i] *= (s*sJer);
				JER_energy[i] *= (s*sJer);

				if(print2)
					std::cout<<"JER: ptNom="<<JER_pt[i]<<", energyNom="<<JER_energy[i]<<"\n";
				

				if(plot){
					hJER_pt_nominal->Fill(JER_pt[i]);
					hJER_energy_nominal->Fill(JER_energy[i]);

				}

      			if(syst){// now if systematics get the JER up downs
					JecApplication::SystematicOptions opts_up{};
                	opts_up.jerVar     = "up";     
					JecApplication::SystematicOptions opts_down{};
                	opts_nom.jerVar     = "down";      
					const double jerFactorUp = apAK4.jerFactor(jAfterUp, jin, opts_up);
					const double jerFactorDown = apAK4.jerFactor(jAfterDown, jin, opts_down);
					JER_pt_Up[i] *= float(jesSystFactor_Up*jerFactorUp);
					JER_energy_Up[i] *= float(jesSystFactor_Up*jerFactorUp);
					JER_pt_Down[i] *= float(jesSystFactor_Down*jerFactorDown);
					JER_energy_Down[i] *= float(jesSystFactor_Down*jerFactorDown);
					if(print2)
						std::cout<<"JER Systematics: Up="<<JER_pt_Up[i]<<", energyUp="<<JER_energy_Up[i]<< ", ptDown="<< JER_pt_Down[i]<< ", energyDown="<<JER_energy_Down[i]<<"\n";
					if(plot){
						hJER_pt_Up->Fill(JER_pt_Up[i]); 
						hJER_pt_Down->Fill(JER_pt_Down[i]);
						hJER_energy_Up->Fill(JER_energy_Up[i]); 
						hJER_energy_Down->Fill(JER_energy_Down[i]);
						hJER_pt_variation->Fill( JER_pt[i], (JER_pt_Up[i]-JER_pt_Down[i])/JER_pt[i] );
					}

				}//end JER systematic


			}//end MC isData check	

	}//end jet loop
	
}

float JEC_Helper::getRawPt( float pt, float rawFactor ){
	float rawPt =  (rawFactor - 1.0) * (-pt);
//	 const double rf = 1.0 - (ptRaw / ptCorr);
	return rawPt;	
}
void JEC_Helper::applyMET( std::vector<float>* ptVec,
                        std::vector<float>* etaVec,
                        std::vector<float>* phiVec,
                        std::vector<float>* areaVec,
						std::vector<float>* rawFactorVec,
						std::vector<float>* muonSubtrVec,
						std::vector<float>* chargedEMFracVec,
						std::vector<float>* neutralEMFracVec,
						float rawMetPt,
						float rawMetPhi,
                        float rho,
                        std::string year,
                        std::string era,
                        float runNum,
						int eventNum,
	   					std::vector<int>* genJetIdx,
                        std::vector<float>* genJetPt,
                        std::vector<float>* genJetEta,
                        std::vector<float>* genJetPhi	){

	std::vector<JecApplication::JetForMet> jetsForMet;
  	std::vector<JecApplication::JerInputs> jersForMet;
  	jetsForMet.reserve(ptVec->size());
  	jersForMet.reserve(ptVec->size());
	
	for( size_t i = 0; i < ptVec->size(); ++i ){
    	JecApplication::JetForMet v;
    	v.phi             = double((*phiVec)[i]);
    	v.eta             = double((*etaVec)[i]);
    	v.area            = double((*areaVec)[i]);
    	v.rawPt           = double(getRawPt((*ptVec)[i], (*rawFactorVec)[i]));
    	v.muonSubtrFactor = double((*muonSubtrVec)[i]);
    	v.chEmEf          = double((*chargedEMFracVec)[i]);
    	v.neEmEf          = double((*neutralEMFracVec)[i]);
    	jetsForMet.push_back(v);


		 JecApplication::JerInputs jin{};
         jin.event = eventNum;
         jin.rho   = rho;
         jin.maxDr = 0.2;

	 if ( !_isData){	 
         const int genIdx = (*genJetIdx)[i];
         if (genIdx > -1 && static_cast<UInt_t>(genIdx) < genJetIdx->size()) {
         	jin.hasGen = true;
            jin.genPt  = (*genJetPt)[genIdx];
            jin.genEta = (*genJetEta)[genIdx];
            jin.genPhi = (*genJetPhi)[genIdx];
         }
		 jersForMet.push_back(jin);
	  }//end mc check
	}//end jet loop
  // Per-event Applier (same pattern as jet producer)
  	JecApplication::Applier applier =
    	[&]() -> JecApplication::Applier {
      	if ( _isData) {
            return JecApplication::Applier::DataAK4(*_cfg, _year, era, print, runNum);
      	} else {
        	return JecApplication::Applier::McAK4(*_cfg, _year, print);
      	}
    }();

	JecApplication::SystematicOptions systOpts_MET_JES_Up{};
	systOpts_MET_JES_Up.jesSystRef = jesSystRef_;
	systOpts_MET_JES_Up.jesSystVar = "Up";
	JecApplication::SystematicOptions systOpts_MET_JES_Down{};
	systOpts_MET_JES_Down.jesSystRef = jesSystRef_;
    systOpts_MET_JES_Down.jesSystVar = "Down";


	//JecApplication::SystematicOptions systOpts_MET_JER_Nom{};
	//systOpts_MET_JER_Nom.jerVar = "nom"; 
	JecApplication::SystematicOptions systOpts_MET_JER_Up{};
	systOpts_MET_JER_Up.jerVar = "up";
	JecApplication::SystematicOptions systOpts_MET_JER_Down{};
	systOpts_MET_JER_Down.jerVar = "down";


  // Call the shared Type-1 MET routine through Applier
  	JecApplication::MetInputs metInputs{rawMetPt, rawMetPhi};
  	const TLorentzVector p4CorrectedMET =
      applier.correctedMet(metInputs, jetsForMet, jersForMet, rho);//, systOpts);

	JEC_MET_pt = float(p4CorrectedMET.Pt()); 
	JEC_MET_phi = float(p4CorrectedMET.Phi());
	// JES and JER met will be the same for data, jer object is always supplied to applier

	if(syst){//MET Systematics
		const TLorentzVector p4CorrectedMET_JES_Up =applier.correctedMet(metInputs, jetsForMet, jersForMet, rho, systOpts_MET_JES_Up);
		const TLorentzVector p4CorrectedMET_JES_Down =applier.correctedMet(metInputs, jetsForMet, jersForMet, rho, systOpts_MET_JES_Down);
		///const TLorentzVector p4CorrectedMET_JER_Nom =applier.correctedMet(metInputs, jetsForMet, jersForMet, rho, sysOpts_MET_JES_Down);	
		const TLorentzVector p4CorrectedMET_JER_Up =applier.correctedMet(metInputs, jetsForMet, jersForMet, rho, systOpts_MET_JER_Up);
		const TLorentzVector p4CorrectedMET_JER_Down =applier.correctedMet(metInputs, jetsForMet, jersForMet, rho, systOpts_MET_JER_Down);
		JES_MET_pt_Up = float( p4CorrectedMET_JES_Up.Pt() );
		JES_MET_pt_Down = float( p4CorrectedMET_JES_Down.Pt() );

		JES_MET_phi_Up = float( p4CorrectedMET_JES_Up.Phi() );
		JES_MET_phi_Down = float( p4CorrectedMET_JES_Down.Phi() );

		JER_MET_pt_Up = float( p4CorrectedMET_JER_Up.Pt() );
		JER_MET_pt_Down = float( p4CorrectedMET_JER_Down.Pt() );

		JER_MET_phi_Up = float( p4CorrectedMET_JER_Up.Phi() );
		JER_MET_phi_Down = float( p4CorrectedMET_JER_Down.Phi() );

	}

	if(print2)
		std::cout<<"Event MET correction: pt="<< rawMetPt<< ", phi="<< rawMetPhi << ", corrPt=" << JEC_MET_pt << ", corrPhi" << JEC_MET_phi << "\n";	
	
	if(print2 && syst){
		std::cout<<"MET Systematics Pt: JES_Up="<< JES_MET_pt_Up << ", JER_Up="<< JER_MET_pt_Up <<", JES_Down="<< JES_MET_pt_Down <<", JER_Down="<< JER_MET_pt_Down <<"\n";
		std::cout<<"MET Systematics Phi: JES_Up="<< JES_MET_phi_Up << ", JER_Up="<< JER_MET_phi_Up <<", JES_Down="<< JES_MET_phi_Down <<", JER_Down="<< JER_MET_phi_Down <<"\n";
	}

	if(plot){
		nominalMetPt->Fill(rawMetPt); 
		corrMetPt->Fill(JEC_MET_pt);
		nominalMetPhi->Fill(rawMetPhi);
		corrMetPhi->Fill(JEC_MET_phi);
		if(syst){
			hJES_MetPt_Up->Fill( JES_MET_pt_Up );
			hJES_MetPt_Down->Fill( JES_MET_pt_Down );
			hJES_MetPhi_Up->Fill( JES_MET_phi_Up );
			hJES_MetPhi_Down->Fill( JES_MET_phi_Up );

			hJER_MetPt_Up->Fill( JER_MET_pt_Up );
			hJER_MetPt_Down->Fill( JER_MET_pt_Down );
			hJER_MetPhi_Up->Fill( JER_MET_phi_Up );
			hJER_MetPhi_Down->Fill( JER_MET_phi_Down );
		
			hJER_MetPt_variation->Fill( JEC_MET_pt, (JER_MET_pt_Up-JER_MET_pt_Down)/JEC_MET_pt );
			hJER_MetPhi_variation->Fill( (JER_MET_phi_Up - JER_MET_phi_Down)/ JEC_MET_phi );
	
		}
	}

}

void JEC_Helper::filterEvents(std::vector<float>* ptVec,
                        std::vector<float>* etaVec,
                        std::vector<float>* phiVec,
                        std::vector<float>* chargedEMFracVec,
                        std::vector<float>* neutralEMFracVec,
						std::vector<int>* tightIdVec,
						std::vector<int>* tightLepVetoVec ){

	nEvent++;
    passEventJVM = true;
	for( size_t i = 0; i < ptVec->size(); ++i ){
				if(plot)//fill every jet pre JVM
					preJVM->Fill( (*etaVec)[i], (*phiVec)[i] );
		
				//check ids manually and skip if non passing
				if ( (*tightIdVec)[i] != 1 || (*tightLepVetoVec)[i] != 1 )
					continue;

                if (_jvmChecker->checkJetInVetoRegion(//-4.0,2.6,50.0,6,0.1,0.1)){
					   double( (*etaVec)[i] ),
                       double( (*phiVec)[i] ),
                       double(  (*ptVec)[i] ),
                        /* jetId: NanoAOD TightLepVeto not always available in MiniAOD */
                        6,
                        double( (*chargedEMFracVec)[i]),
                        double((*neutralEMFracVec)[i]))) {
						
                    passEventJVM = false;
					nVeto++;
                    break; // No need to loop over the remaining jets.
					
                }
				if(plot && passEventJVM)
					postJVM->Fill( (*etaVec)[i], (*phiVec)[i] );

    }
	if(print2)
	std::cout<<"Event JVM status="<<passEventJVM<<"\n";

		
}

