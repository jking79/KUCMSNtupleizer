



/* Here are the allowed years for MC and data:
 * std::vector<std::string> mcYears = {
        "2016Pre", 
        "2016Post", 
        "2017", 
        "2018",
        "2022Pre", "2022Post", 
        "2023Pre", "2023Post", "2024", 
        "2025", "2026"
    };

 *
 /////format here for data is { year, Era } !!!!!/////////////
 std::vector<std::pair<std::string, std::string>> dataYearsEras = {
     {"2016Pre",  "Era2016PreAll"},
     {"2016Post", "Era2016PostAll"},
     {"2017", "Era2017All"},
     {"2018", "Era2018All"},
     {"2022Pre",  "Era2022PreAll"}, {"2022Post", "Era2022PostAll"},
     {"2023Pre",  "Era2023PreAll"}, {"2023Post", "Era2023PostAll"},
     {"2024", "Era2024All"},
     {"2025", "Era2025All"},
     {"2026", "Era2026All"}
    };

 * */

#if defined(__CLING__)
#pragma cling add_include_path("../corrlib/include")
#pragma cling add_library_path("../corrlib/lib")
#pragma cling load("libcorrectionlib.so")
#endif

// correctionlib
//#include <correction.h>

// Base Reader and Application
//#include "./JecConfigReader.h"
//#include "./JecApplication.h"
//#include "./JvmConfigReader.h"
//#include "./JvmApplication.h"

#include <string>
#include <vector>
#include <optional>
// correctionlib
#include <correction.h>

#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
namespace JecConfigReader {
    class JecConfig;
}
namespace JvmConfigReader{
	class JvmConfig;
	class Jvm;
}
namespace JvmApplication{
	class VetoChecker;
}


class JEC_Helper{

	public:	
	JecConfigReader::JecConfig* _cfg;
	std::optional<correction::Correction::Ref> jesSystRef_;
	JvmApplication::VetoChecker* _jvmChecker;
	bool _isData{};
	std::string _year{};
	//Nominal JES corrections
	std::vector<float> JES_pt{};
	std::vector<float> JES_energy{};

	//Nominal JER corrections
	std::vector<float> JER_pt{};
	std::vector<float> JER_energy{};

	//JES Systematics
	std::vector<float> JES_pt_Up{};
	std::vector<float> JES_energy_Up{};
	std::vector<float> JES_pt_Down{};
	std::vector<float> JES_energy_Down{};

	//JER Systematics
	std::vector<float> JER_pt_Up{};
	std::vector<float> JER_energy_Up{};
	std::vector<float> JER_pt_Down{};
	std::vector<float> JER_energy_Down{};

	//Type 1 MET Corrections
	float JEC_MET_pt{};
	float JEC_MET_phi{};

		//MET Systematics
	float JES_MET_pt_Up{};
	float JES_MET_pt_Down{};
	
	float JES_MET_phi_Up{};
	float JES_MET_phi_Down{};

	float JER_MET_pt_Up{};
	float JER_MET_pt_Down{};

	float JER_MET_phi_Up{};
	float JER_MET_phi_Down{};

	//JVM 
	bool passEventJVM;
	int nVeto=0;
	int nEvent=0;


	//debug print bool
	//hardcoded here, can change public members directly after instantiation or hardcode here
	bool print = false;//internal printing of JEC classes
	bool print2 = true;// event level printing
	bool plot = true;//generate all plots as outfile.root
	bool syst = true;//do up+down systematics if MC

	TFile* outfile;	
	//JES Histograms
	TH1D* hpt_nom;
	TH1D* hJES_pt;
	TH1D* henergy_nom;
	TH1D* hJES_energy;

	//MET correction Histograms
	TH1D* nominalMetPt;
	TH1D* corrMetPt;
	TH1D* nominalMetPhi;
	TH1D* corrMetPhi;

	TH1D* hJER_energy_nominal;
	TH1D* hJER_pt_nominal;

	//Jet and MET systematic Histograms
	TH1D* hJES_pt_Up;
	TH1D* hJES_pt_Down;
	TH1D* hJES_energy_Up;
	TH1D* hJES_energy_Down;
	
	TH1D* hJER_pt_Up;
	TH1D* hJER_pt_Down;
	TH1D* hJER_energy_Up;
	TH1D* hJER_energy_Down;
	
	TH1D* hJES_MetPt_Up;
	TH1D* hJES_MetPt_Down;
	TH1D* hJES_MetPhi_Up;
	TH1D* hJES_MetPhi_Down;

	TH1D* hJER_MetPt_Up;
	TH1D* hJER_MetPt_Down;
	TH1D* hJER_MetPhi_Up;
	TH1D* hJER_MetPhi_Down;

	TH2D* hJER_pt_variation;
	TH2D* hJER_MetPt_variation;
	TH1D* hJER_MetPhi_variation;
	
	//JVM maps
	TH2D* preJVM;
	TH2D* postJVM;


	JEC_Helper(bool isData, std::string year, std::string era, 
			std::string ak4path = "./JecConfigAK4.json", 
			std::string ak8path = "./JecConfigAK8.json", 
			std::string jerpath = "./jer_smear.json.gz", 
			std::string jvmpath = "./JvmConfig.json");	
		
	void LoadEvent( std::vector<float>* ptVec,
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
                        std::vector<int>* genJetIdx = nullptr,
                        std::vector<float>* genJetPt = nullptr,
                        std::vector<float>* genJetEta = nullptr,
                        std::vector<float>* genJetPhi = nullptr	);
			

	//modify class memebers directly when generating corrected pts
	void applyJES(  std::vector<float>* ptVec,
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
                        std::vector<float>* genJetPhi	);

	//helper to get raw pt
	float getRawPt( float pt, float rawFactor );
	void applyMET( std::vector<float>* ptVec,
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
                        std::vector<float>* genJetPhi );
	
	//jvm helper
	void filterEvents(std::vector<float>* ptVec,
                        std::vector<float>* etaVec,
                        std::vector<float>* phiVec,
                        std::vector<float>* chargedEMFracVec,
                        std::vector<float>* neutralEMFracVec,
						std::vector<int>* tightIdVec,
                        std::vector<int>* tightLepVetoVec );


};
