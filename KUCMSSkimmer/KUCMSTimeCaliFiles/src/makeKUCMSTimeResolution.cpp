//////////////////////////////////////////////////////////////////////
// -*- C++ -*-
//`
//
// Original Author:  Jack W King III
//         Created:  Fri, 20 Dec 2024
//
//////////////////////////////////////////////////////////////////////

#include "KUCMS_TimeCalibration.hh"
#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <iostream>
#include <string>

// Command-line driver for resolution fitting and smearing-map production.
// Argument parsing stays here; histogram loading and fitting are delegated to
// KUCMS_TimeCalibration.
namespace {

  bool parseBoolArg( const std::string& value ){
    std::string lower = value;
    std::transform( lower.begin(), lower.end(), lower.begin(),
    []( unsigned char c ){ return std::tolower(c); } );

    if( lower == "1" || lower == "true"  || lower == "t" ||
    lower == "yes" || lower == "y"     || lower == "on" ) return true;

    if( lower == "0" || lower == "false" || lower == "f" ||
    lower == "no" || lower == "n"     || lower == "off" ) return false;

    std::cerr << "Invalid boolean argument: '" << value << "'\n"
    << "Use one of: true/false, 1/0, yes/no, on/off."
    << std::endl;
    std::exit( 2 );
  }//<<>>bool parseBoolArg( const std::string& value )

  void printUsage( const char* exe ){
    std::cout << "Usage:\n"
    << "  " << exe << " [scale] [usecali] [smear] [name_ext]\n\n"
    << "Defaults reproduce the current hard-coded call:\n"
    << "  inputfilename = ecal_config/kucmsTimeCaliR25PrmptTFile.txt\n"
    << "  scale    = true\n"
    << "  usecali  = false\n"
    << "  smear    = false\n"
    << "  name_ext = _eg_25Cp_xa_pm24b1200_v0422\n\n"
    << "Examples:\n"
    << "  " << exe << " true false false _eg_25Dp_xa_pm24b1200_v0422\n"
    << "  " << exe << " 1 0 0 _eg_25Ep_xa_pm24b1200_v0422\n";
  }//<<>>void printUsage( const char* exe )

} // namespace

// ------------------------------------------- main function ------------------------------------------------------------
int main ( int argc, char *argv[] ){

  ///////////////////////////////////////////////////////////////////
  // this section should be moved to run file --- DONE --------------
  // no need to "recreate" cali maps every time, they will be saved -
  ///////////////////////////////////////////////////////////////////
  // standard usage for applying calibrations :
  // KUCMS_TimeCalibration theCali;
  // theCali.setTag( tag );
  // 	-- or to use default skip this step
  // 	-- only needs to be done once unless you want to change the tag to use
  // time = time - theCali.getCalibration( rechitDetID, run );
  //
  // to get smeared time :
  // theCali.setSmearTag( tag );
  //  -- or to use default skip this step
  //  -- only needs to be done once unless you want to change the tag to use
  // time = theCali.getSmearedTime( time, amplitude );
  ///////////////////////////////////////////////////////////////////

  // Cali Tags : Tags for calibrations to use
  std::string r2EOY( "EOY_R2_MINI" );
  std::string r2Fall17AOD( "RunIIFall17DRPremix" );
  std::string r2Fall17MINIAOD( "RunIIFall17MiniAODv2" );
  std::string r2UL( "UL_R2_MINI" );

  // IOV tags :  defines IOV periods to make calibration maps
  // for mc use "mc" for TTIov and XIov

  //-----//////////  IOV tags : making tt cali file :
  //std::string r2ulTag( "r2ul" );
  std::string r2ulTag( "r2ultt" );
  std::string mctag( "mc" );
  std::string xiovtag( "prompt" );

  std::string r3TagTT( "r3tt" );
  std::string r3TagX( "r3x" );

  //std::string inputfilename( "ecal_config/kucmsTimeCaliTestTFile.txt");
  ////std::string inputfilename( "ecal_config/kucmsTimeCaliR17EOYTFile.txt");

  //std::string inputfilename( "ecal_config/kucmsTimeCaliR18MCGjetsTFile.txt");
  //std::string inputfilename( "ecal_config/kucmsTimeCaliR18MCQCDTFile.txt");

  std::string inputfilename( "ecal_config/kucmsTimeCaliR26PrmptTFile.txt");
  //std::string inputfilename( "ecal_config/kucmsTimeCaliR25PrmptTFile.txt");
  //std::string inputfilename( "ecal_config/kucmsTimeCaliR24ReRecoTFile.txt");
  //std::string inputfilename( "ecal_config/kucmsTimeCaliR23ReRecoTFile.txt");
  //std::string inputfilename( "ecal_config/kucmsTimeCaliR22ReRecoTFile.txt");

  //std::string inputfilename( "ecal_config/kucmsTimeCaliR18ULv2GT36TFile.txt");
  //std::string inputfilename( "ecal_config/kucmsTimeCaliR17ULv2TFile.txt");
  //std::string inputfilename( "ecal_config/kucmsTimeCaliR16ULv2TFile.txt");

  ////std::string eosdir("root://cmseos.fnal.gov//store/user/jaking/");// input parameter!
  ////std::string eosdir("root://cmseos.fnal.gov//store/user/lpcsusylep/jaking/");
  std::string eosdir("/store/user/lpcsusylep/jaking/");
  //std::string eosdir("/store/user/jaking/");

  //std::string indir("KUCMSNtuple/gammares_ul16v2/");
  //std::string indir("KUCMSNtuple/gammares_ul17v2/");
  //std::string indir("gammares_ul18v2gt36/");


  //std::string indir("KUCMSNtuple/gammares_R22_22sept23/");
  //std::string indir("KUCMSNtuple/gammares_R23_22sept23/");
  //std::string indir("KUCMSNtuple/gammares_R24_m6n15/");
  //std::string indir("KUCMSNtuple/gammares_prmt25/");
  std::string indir("KUCMSNtuple/gammares_prmt26/");

  //std::string indir("KUCMSNtuple/");

  bool doScale = true;
  bool useCali = true;
  bool doSmear = false;
  std::string nameExt( "_eg_25Cp_xa_pm24b1200_v0422" );

  if( argc > 1 ){
    std::string firstArg( argv[1] );
    if( firstArg == "-h" || firstArg == "--help" ) printUsage( argv[0] );
  }//<<>>if( argc > 1 )

  if( argc > 6 ){
    std::cerr << "Too many arguments.\n";
    printUsage( argv[0] );
    return 2;
  }//<<>>if( argc > 6 )

  if( argc > 1 ) inputfilename = argv[1];
  if( argc > 2 ) doScale = parseBoolArg( argv[2] );
  if( argc > 3 ) useCali = parseBoolArg( argv[3] );
  if( argc > 4 ) doSmear = parseBoolArg( argv[4] );
  if( argc > 5 ) nameExt = argv[5];

  // Resolution processing only reads the local calibration maps. Load them in
  // READ mode, build the in-memory maps, and close the ROOT files immediately.
  KUCMS_TimeCalibration theCali(false,false,true);
  if( not theCali.HasValidCaliMaps() ) return EXIT_FAILURE;
  theCali.setUseLocalCali();
  theCali.SetEosDir(eosdir);
  theCali.SetInDir(indir);


  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

  // set resoltuions
  //RunIISummer20UL18RECO 25.89 1.31 0.1065 38.84 0.0 0.0853
  //r2_eoy17 31.3 2.9 0.1608 31.3 2.9 0.1608
  //r2_ul16 26.3 1.87 0.1606 34.48 1.05 0.1933
  //r2_ul17 26.55 1.51 0.1447 33.14 1.59 0.2075
  //r2_ul18 26.12 6.69 0.1006 42.03 0.0 0.3041
  //r2_ul18_mc 26.06 1.17 0.1077 39.68 0.0 0.0888
  //r3_p22 25.5 6.51 0.1728 43.0 0.0 0.2495
  //r3_p23 27.81 8.76 0.1338 41.49 0.0 0.3146
  //r3_p24 23.41 1.39 0.1707 35.10 7.27 0.2533
  //r3_p25 16.06 8.47 0.1354 17.97 8.76 0.1095
  //r3_p25unc 26.09 7.56 0.1109 26.71 5.61 0.1335
  //theCali.SetResParamters( "RunIISummer20UL18RECO", 25.89, 1.31, 0.1065, 38.84, 0.00, 0.0853 );
  //theCali.SetResParamters( "r2_ul18", 26.12, 7.60, 0.1006, 42.03, 0.00, 0.3041 );
  //theCali.SetResParamters( "r2_ul18_mc",  26.04, 1.19, 0.1078, 38.69, 0.00, 0.0843 );
  //theCali.SetResParamters( "r2_ul17", 26.55, 1.51, 0.1447, 33.14, 1.59, 0.2075 );
  //theCali.SetResParamters( "r2_ul16", 26.30, 1.87, 0.1606, 34.48, 1.05, 0.1933 );
  //theCali.SetResParamters( "r2_eoy17", 31.3, 2.9, 0.1608, 31.3, 2.9, 0.1608 );
  //theCali.SaveResFile();

  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

  // set external calibration :
  //std::string exttag = "r324fpmt";
  //std::string exttag = "r324fcc";
  //std::string extdir = "/uscms/home/jaking/nobackup/el8/ecaltiming/CMSSW_14_0_11/src/GammaResTool/GammaResTool/macros/cali_root_files/";
  //std::string calihistnamecc = "KURes_14011_v12_DEGPD_MiniAOD_ECAL_CC_HCAL_DI-v3_Cali.root";
  //std::string calihistnamert = "KURes_14011_v12_DEGPD_MiniAOD_Run2024F_Cali.root";
  //std::string mapname = "Run3_2024F_Prompt";
  //std::string mapname = "Run3_2024F_CCVal";
  //int startr = 1;
  //int endr = 999999;
  //std::string calihist = extdir+calihistnamert;
  //std::string calihist = extdir+calihistnamecc;
  //theCali.LoadExtCali( calihist, mapname, exttag, startr, endr );
  //theCali.useExtCali( true );
  //theCali.setTag( exttag );

  // 2d resolution maps
  ////  - 2d res plot  -- defaults to : false, true, false, "" ( scale, usecali, smear, name ext )
  ////theCali.plot2dResolutionEGR( inputfilename );

  // 2d resolution maps smeared/uncali
  ////theCali.plot2dResolutionEGR( inputfilename, true, false, false, "_nocali" );// input, scale, usecali
  ////theCali.setSmearTag("EG300202_DYF17");
  ////theCali.plot2dResolutionEGR( inputfilename, true, true, true, "_smeared" );// input, scale, usecali, smear, name ext

  // make resolution paramters for iov periods
  ////theCali.doResTimeFits();
  ////theCali.SaveCaliRunFile();

  // make resolution paramters for smearing
  ////std::string sourceTag = "DYJetsToLLRunIIFall17AOD_0_X_ZEE_Data_Hist";
  ////std::string run = "304476";
  ////std::string destTag = "EG_EOY_MINI_" + run + "_X_ZEE_Data_Hist";
  ////std::string smearTag = "EG" + run + "_DYF17";
  ////theCali.makeSmearTag( sourceTag, destTag, smearTag );
  ////theCali.SaveSmearFile();

  // standard resolution
  ////std::string histName = "DYJetsToLLRunIIFall17AOD_0_X_ZEE_Data_Hist_Smeared_v4";
  ////std::string histName = "EG_EOY_MINI_304476_X_SRO_Data_Hist_NoCali_nocali_v4";
  ////theCali.load2DResHist( histName );
  ////theCali.doResTimeFit( histName );

  //--------------------------------------------------------------------------------
  // extended range 2D /// -----------------    set vars here ---------------------
  //--------------------------------------------------------------------------------

  //theCali.setLowEnergy( false ); // true is default
  ////theCali.setUseEffEnergy( true );

  // Gain selection for plot2dResolutionEGR():
  //   useGainSwitch(true,true) accepts gain IDs 1, 2, 3, and 4.  When calibration is
  //   enabled, each rechit receives the correction for its actual gain ID.
  //   useGainSwitch(true,false) accepts only pairs whose two rechits both match
  //   setUseGainID(): 1=no switch, 2=GS6 only, 3=GS1 only, 4=both flags set.
  //   setUseGainID() defaults to 1 and only controls selection when the second
  //   useGainSwitch argument is false; it does not override per-rechit calibration.
  //   Do not use useGainSwitch(false,...) for calibrated mixed-gain plots because
  //   the full-rechit gain flags will not be consulted.
  // Choose one mode:

  theCali.useGainSwitch( true, true ); // all gain categories

  //theCali.useGainSwitch( true, false );
  //theCali.setUseGainID( 1 ); // gain 1 only -- default
  //theCali.setUseGainID( 2 ); // GS6 only
  //theCali.setUseGainID( 3 ); // GS1 only
  //theCali.setUseGainID( 4 ); // both GS1 and GS6 flags set

  theCali.setIsCC(true);
  //theCali.setDoUnCC(true);
  ////theCali.setIsCC(false);//default

  // MC-suffixed tags automatically use the seventh column as the sample weight.
  // For ambiguous tags, setDoMC(true) forces weighted input; false forces unit weights.
  //theCali.setDoMC(true);
  //theCali.setDoMC(false);

  ////theCali.setDoEE( false ); depreciated - now do EB & EE at the same time
  ////theCali.setDoEE( true ); depreciated - now do EB & EE at the same time
  ////theCali.SetXBinStr( "VARIABLE 10 15 20 25 30 40 50 60 80 100 125 150 175 200 225 250 300 400 600" ); // : xr
  ////theCali.SetXBinStr( "VARIABLE 5 15 20 25 30 40 50 75 100 125 150 175 200 225 250 300 400 600 800 1600" ); // : xlg  llpana LG resfit ( old xa )

  theCali.SetXBinStr( "VARIABLE 5 15 20 25 30 40 50 75 100 125 150 175 200 225 250 300 400 600 800 1600 3200" ); // : xa  llpana HG resfit default
  ////theCali.SetXBinStr( "VARIABLE 1.0 2.0 3.0 4.0 5.0 7.5 10.0 12.5 15.0 17.5 20.0 25.0 30.0 40.0 50.0 70.0 90.0" ); // xer
  ////theCali.SetXBinStr( "VARIABLE 1.0 2.0 3.0 4.0 5.0 7.5 10.0 12.5 15.0 17.5 20.0 22.5 25.0 30.0 40.0 60.0 120.0" ); // xea
  ////theCali.SetXBinStr( "VARIABLE 10 15 20 25 30 40 50 60 80 100 125 150 175 200 225 250 300 400 600" ); // : ecal real
  //-theCali.SetXBinStr( "VARIABLE 10 15 20 25 30 40 50 75 100 125 150 175 200 225 250 300 400 600 800 1200 1600 2200" ); // : xgs ecal
  //////theCali.SetXBinStr( "VARIABLE 5 10 15 20 25 30 40 50 75 100 125 150 175 200 225 250 300 400 1800" ); // xj : justin
  //////theCali.SetXBinStr( "VARIABLE 5 20 25 30 40 50 75 100 125 150 175 200 225 250 300 400 600 1200" ); // xb : * w/LE
  //--------------------------------------------------------
  // my cali time profile?
  ////theCali.SetYBinStr( "CONSTANT 1800 -9 9" ); // jack  ( 10 ps )
  //theCali.SetYBinStr( "CONSTANT 240 -3 3" ); // ecal ( 25 ps ) -- ecalDPG
  ////theCali.SetYBinStr( "CONSTANT 480 -6 6" ); // ecal ( 25 ps )
  ////theCali.SetYBinStr( "CONSTANT 720 -9 9" ); // ( 25 ps )
  ////theCali.SetYBinStr( "CONSTANT 360 -9 9" ); // ( 50 ps  )
  ////theCali.SetYBinStr( "CONSTANT 240 -12 12" ); ( 100 ps )
  //--------------------------------------------------------

  // justin profile y bins
  theCali.SetYBinStr( "CONSTANT 1200 -24 24" ); // full range ( 40 ps ) -- llpana default
  ////theCali.SetYBinStr( "CONSTANT 240 -12 12" ); // justin ( 100 ps )
  ////theCali.SetYBinStr( "CONSTANT 360 -12 12" ); // justin ( 67 ps )
  ////theCali.SetYBinStr( "CONSTANT 180 -6 6" ); // justin ( 67 ps )
  ////theCali.SetYBinStr( "CONSTANT 180 -3 3" ); // justin ( 33 ps )
  //--------------------------------------------------------
  // special 2d input file
  ////std::string inputfilename( "kucmsTimeCaliR17Plot2DFullRunFile.txt" );
  ////std::string inputfilename( "kucmsTimeCaliR24FCCvRtTFile.txt");
  //std::string inputfilename( "ecal_config/kucmsTimeCaliR18ULTFile.txt");
  ///////std::string inputfilename( "ecal_config/kucmsTimeCaliR18ULMCTFile.txt");

  // -----------------------------------------------------
  // CONDOR / Commandline  Inputs
  //-------------------------------------------------------
  //theCali.setCondorJob( true );
  //theCali.plot2dResolutionEGR( inputfilename, doScale, useCali, doSmear, nameExt );


  // ------------------------------------------------------
  // script inputs
  //-------------------------------------------------------
  //theCali.plot2dResolutionEGR( inputfilename, true, false, false, "_xa_pm9b720_r325" );// scale, cali, smear

  //theCali.plot2dResolutionEGR( inputfilename, true, false, false, "_eg_22_22sept23_xa_pm24b1200_v0620" );
  //theCali.plot2dResolutionEGR( inputfilename, true, false, false, "_eg_23_22sept23_xa_pm24b1200_v0618" );

  //theCali.plot2dResolutionEGR( inputfilename, true, true, false, "_eg_16UL_miniAODv2_xa_pm24b1200_v0731" );
  //theCali.plot2dResolutionEGR( inputfilename, true, true, false, "_eg_16UL_miniAODv2_lg_xa_pm24b1200_v0801" );
  //theCali.plot2dResolutionEGR( inputfilename, true, true, false, "_eg_17UL_miniAODv2_xa_pm24b1200_v0801" );
  //theCali.plot2dResolutionEGR( inputfilename, true, true, false, "_eg_17UL_miniAODv2_lg_xa_pm24b1200_v0801" );
  //theCali.plot2dResolutionEGR( inputfilename, true, true, false, "_eg_18UL_D_miniAODv2_lg_xa_pm24b1200_v0802" );
  //theCali.plot2dResolutionEGR( inputfilename, true, true, false, "_eg_18UL_ABC_miniAODv2_lg_xa_pm24b1200_v0804" );
  //theCali.plot2dResolutionEGR( inputfilename, true, true, false, "_eg_22_22sept23_xa_pm24b1200_v0805" );
  //theCali.plot2dResolutionEGR( inputfilename, true, true, false, "_eg_22_22sept23_lg_xa_pm24b1200_v0805" );
  //theCali.plot2dResolutionEGR( inputfilename, true, true, false, "_eg_23_22sept23_xa_pm24b1200_v0805" );
  //theCali.plot2dResolutionEGR( inputfilename, true, true, false, "_eg_23_22sept23_lg_xa_pm24b1200_v0805" );
  //theCali.plot2dResolutionEGR( inputfilename, true, true, false, "_eg_24_miniAODv6_lg_xa_pm24b1200_v0808" );
  //theCali.plot2dResolutionEGR( inputfilename, true, true, false, "_eg_25_prompt_lg_xa_pm24b1200_v0817" );
  //theCali.plot2dResolutionEGR( inputfilename, true, true, false, "_eg_18MC_QCD_xa_pm24b1200_v0818" );
  //theCali.plot2dResolutionEGR( inputfilename, true, true, false, "_eg_18MC_QCD_lg_xa_pm24b1200_v0818" );
  //theCali.plot2dResolutionEGR( inputfilename, true, true, false, "_eg_18MC_SQCD_xa_pm24b1200_v0822" )

  //if(
  //  not theCali.plot2dResolutionEGR( inputfilename, true, true, false, "_eg_26_prompt_hg_xa_pm24b1200_v0819" )
  //) return EXIT_FAILURE;

  // Batch mode: produces gain-1-only and all-gains plots, with calibrated
  // and uncalibrated sets when maps exist for the input tag (otherwise uncalibrated only).
  if(

    //not theCali.plot2dResolutionEGR( inputfilename, true, true, false, "_eg_16UL_miniv2_xa_pm24b1200_v0826", true ) // batchMode
    //not theCali.plot2dResolutionEGR( inputfilename, true, true, false, "_eg_17UL_miniv2_xa_pm24b1200_v0826", true ) // batchMode
    //not theCali.plot2dResolutionEGR( inputfilename, true, true, false, "_eg_18UL_miniv2_xa_pm24b1200_v0826", true ) // batchMode
    //not theCali.plot2dResolutionEGR( inputfilename, true, true, false, "_eg_18UL_ABC_miniv2_xa_pm24b1200_v0826", true ) // batchMode
    //not theCali.plot2dResolutionEGR( inputfilename, true, true, false, "_eg_18UL_D_miniv2_xa_pm24b1200_v0826", true ) // batchMode
    //not theCali.plot2dResolutionEGR( inputfilename, true, true, false, "_eg_22_22sept23_xa_pm24b1200_v0826", true ) // batchMode
    //not theCali.plot2dResolutionEGR( inputfilename, true, true, false, "_eg_23_22sept23_xa_pm24b1200_v0826", true ) // batchMode
    //not theCali.plot2dResolutionEGR( inputfilename, true, true, false, "_eg_24_miniAODv6_xa_pm24b1200_v0826", true ) // batchMode
    //not theCali.plot2dResolutionEGR( inputfilename, true, true, false, "_eg_25_prompt_xa_pm24b1200_v0826", true ) // batchMode
	//not theCali.plot2dResolutionEGR( inputfilename, true, true, false, "_eg_26_prompt_xa_pm24b1200_v0826", true ) // batchMode
    //not theCali.plot2dResolutionEGR( inputfilename, true, true, false, "_eg_18_qcdmc_xa_pm24b1200_v0826", true ) // batchMode
    //not theCali.plot2dResolutionEGR( inputfilename, true, true, false, "_eg_25_prompt_xa_pm24b1200_v1125", true ) // batchMode
	not theCali.plot2dResolutionEGR( inputfilename, true, true, false, "_eg_26_prompt_xa_pm24b1200_v1130", true ) // batchMode

  ) return EXIT_FAILURE;

  /////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

  //theCali.setMCResTag("r2_ul16");
  //theCali.plot2dResolutionEGR( inputfilename, true, true, false, "_eg_18MC_xa_pm24b1200_v0204" );
  //theCali.plot2dResolutionEGR( inputfilename, true, true, false, "_eg_18MC_xa_pm24b1200_v0116" );
  //theCali.plot2dResolutionEGR( inputfilename, true, true, true, "_eg_18MC_smUL16_xa_pm24b1200_v0201" );


  ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  // extended range resfit

/*

  ////theCali.SetXBinStr( "VARIABLE 5 10 15 20 25 30 40 50 75 100 125 150 175 200 225 250 300 400 600 1200 1800" ); // : xa
  ////theCali.SetXBinStr( "VARIABLE 5 10 15 20 25 30 40 50 75 100 125 150 175 200 225 250 300 400 600 800 1000 1200 1800" ); // : ecal
  ////theCali.SetXBinStr( "VARIABLE 1.0 2.0 3.0 4.0 5.0 7.5 10.0 12.5 15.0 17.5 20.0 22.5 25.0 30.0 40.0 60.0 120.0" ); // xea
  ////theCali.SetXBinStr( "VARIABLE 5 20 25 30 40 50 75 100 125 150 175 200 225 250 300 400 600 1200" ); // xb : * w/LE
  ////theCali.SetXBinStr( "VARIABLE 5 10 15 20 25 30 40 50 75 100 125 150 175 200 225 250 300 400 1800" ); // xj
  ////theCali.SetXBinStr( "VARIABLE 10 15 20 25 30 40 50 60 80 100 125 150 175 200 225 250 300 400 600" ); // : xr
  ////theCali.SetXBinStr( "VARIABLE 1.0 2.0 3.0 4.0 5.0 7.5 10.0 12.5 15.0 17.5 20.0 25.0 30.0 40.0 50.0 70.0 90.0" ); // xer
  ////theCali.SetXBinStr( "VARIABLE 10 15 20 25 30 40 50 75 100 125 150 175 200 225 250 300 400 600 800 1200 1600 2200" ); // : xgs ecal
  ////theCali.SetXBinStr( "VARIABLE 5 10 15 20 25 30 40 50 75 100 125 150 175 200 225 250 300 400 600 1200 1800 2200" );
  /////////////////////////////// : xa ( xaext+ 2200 )

  ////theCali.SetXBinStr( "VARIABLE 5 15 20 25 30 40 50 75 100 125 150 175 200 225 250 300 400 600 800 1600" ); // : xa 2018UL DRO
  ////theCali.SetXBinStr( "VARIABLE 5 15 20 25 30 40 50 75 100 125 150 175 200 225 250 300 400 600 800 1600" ); // : xa llpana LG resfit
  //  theCali.SetXBinStr( "VARIABLE 5 15 20 25 30 40 50 75 100 125 150 175 200 225 250 300 400 600 800 1600 3200" ); // : xa llpana HG resfit


  //std::string histName1 = "ResMap_378971_387721_DRO_Data_Hist_NoCali_eg_24p_xa_pm24b1200_v0119_EB";
  //std::string histName2 = "ResMap_378971_387721_DRO_Data_Hist_NoCali_eg_24p_xa_pm24b1200_v0119_EE";
  //std::string histName3 = "ResMap_378971_387721_SRO_Data_Hist_NoCali_eg_24p_xa_pm24b1200_v0119_EB";
  //std::string histName4 = "ResMap_378971_387721_SRO_Data_Hist_NoCali_eg_24p_xa_pm24b1200_v0119_EE";

  //std::string histName1 = "ResMap_378971_387721_DRO_Data_Hist_eg_24p_xa_pm24b1200_v0119_EB";
  //std::string histName2 = "ResMap_378971_387721_DRO_Data_Hist_eg_24p_xa_pm24b1200_v0119_EE";
  //std::string histName3 = "ResMap_378971_387721_SRO_Data_Hist_eg_24p_xa_pm24b1200_v0119_EB";
  //std::string histName4 = "ResMap_378971_387721_SRO_Data_Hist_eg_24p_xa_pm24b1200_v0119_EE";

  //
  //theCali.Set2DResTFileName( "egres_DEGPD_AODSIM_R24_Fprompt_v3_14011_v12_resplots.root" );
  //theCali.Set2DResTFileName( "egres_DEGPD_AODSIM_R24_ECAL_v3_14011_v12_resplots.root" );
  //

  //std::string histName = "ResMap_275600_283900_DRO_Data_Hist_eg_16UL_xa_pm24b1200_v0127_EB";
  //std::string histName = "ResMap_0_999999_DRO_Data_Hist_NoCali_Smeared_eg_18MC_xa_pm24b1200_v0130_EB";
  //std::string histName = "ResMap_0_999999_DRO_Data_Hist_NoCali_Smeared_eg_18MC_xa_pm24b1200_v0129_EE";
  //std::string histName = "ResMap_0_999999_DRO_Data_Hist_NoCali_Smeared_eg_18MC_smUL17_xa_pm24b1200_v0201_EE";
  //std::string histName = "ResMap_0_999999_DRO_Data_Hist_NoCali_Smeared_eg_18MC_smUL16_xa_pm24b1200_v0201_EE";

  //std::string histName = "ResMap_0_999999_DRO_Data_Hist_eg_18MC_xa_pm24b1200_v0204_EE";

  //std::string histName1 = "ResMap_387900_400000_DRO_Data_Hist_NoCali_eg_25p_xa_pm24b1200_v0210_EB";
  //std::string histName2 = "ResMap_387900_400000_DRO_Data_Hist_NoCali_eg_25p_xa_pm24b1200_v0210_EE";
  //std::string histName3 = "ResMap_387900_400000_SRO_Data_Hist_NoCali_eg_25p_xa_pm24b1200_v0210_EB";
  //std::string histName4 = "ResMap_387900_400000_SRO_Data_Hist_NoCali_eg_25p_xa_pm24b1200_v0210_EE";

  //std::string histName1 = "ResMap_387742_398903_DRO_Data_Hist_eg_25p_xa_pm24b1200_v0305_EB";
  //std::string histName2 = "ResMap_387742_398903_DRO_Data_Hist_eg_25p_xa_pm24b1200_v0305_EE";
  //std::string histName3 = "ResMap_387742_398903_SRO_Data_Hist_eg_25p_xa_pm24b1200_v0305_EB";
  //std::string histName4 = "ResMap_387742_398903_SRO_Data_Hist_eg_25p_xa_pm24b1200_v0305_EE";

  //    std::string histName1 = "ResMap_387742_398903_DRO_Data_Hist_eg_25p_uncor_xa_pm24b1200_v0316_EB";
  //    std::string histName2 = "ResMap_387742_398903_DRO_Data_Hist_eg_25p_uncor_xa_pm24b1200_v0316_EE";
  //    std::string histName3 = "ResMap_387742_398903_SRO_Data_Hist_eg_25p_uncor_xa_pm24b1200_v0316_EB";
  //    std::string histName4 = "ResMap_387742_398903_SRO_Data_Hist_eg_25p_uncor_xa_pm24b1200_v0316_EE";

  //std::string histName = "ResMap_387742_398903_DRO_Data_Hist_eg_25p_xa_pm24b1200_v0422_EB";
  //std::string histName = "ResMap_387742_398903_SRO_Data_Hist_eg_25p_xa_pm24b1200_v0422_EB";

  //std::string histName1 = "ResMap_387742_398903_SRO_Data_Hist_NoCali_eg_25p_xa_pm24b1200_v0422_EB";
  //std::string histName2 = "ResMap_387742_398903_DRO_Data_Hist_NoCali_eg_25p_xa_pm24b1200_v0422_EB";
  //std::string histName3 = "ResMap_387742_398903_SRO_Data_Hist_NoCali_eg_25p_xa_pm24b1200_v0422_EE";
  //std::string histName4 = "ResMap_387742_398903_DRO_Data_Hist_NoCali_eg_25p_xa_pm24b1200_v0422_EE";

  //std::string histName1 = "ResMap_387742_398903_SRO_Data_Hist_UnCorr_eg_25p_xa_pm24b1200_v0422_EB";
  //std::string histName2 = "ResMap_387742_398903_SRO_Data_Hist_UnCorr_eg_25p_xa_pm24b1200_v0422_EE";
  //std::string histName3 = "ResMap_387742_398903_DRO_Data_Hist_UnCorr_eg_25p_xa_pm24b1200_v0422_EB";
  //std::string histName4 = "ResMap_387742_398903_DRO_Data_Hist_UnCorr_eg_25p_xa_pm24b1200_v0422_EE";

  //std::string histName1 = "ResMap_0_999999_DRO_Data_Hist_eg_18ULQCDMC_HG_xa_pm24b1200_v0527_EB";
  //std::string histName2 = "ResMap_0_999999_DRO_Data_Hist_eg_18ULQCDMC_LG_xa_pm24b1200_v0527_EB";
  //std::string histName3 = "ResMap_0_999999_DRO_Data_Hist_eg_18ULQCDMC_HG_xa_pm24b1200_v0527_EE";
  //std::string histName4 = "ResMap_0_999999_DRO_Data_Hist_eg_18ULQCDMC_LG_xa_pm24b1200_v0527_EE";


  //std::string histName1 = "ResMap_387742_398903_DRO_Data_Hist_NoCali_lg_nocali_cc_eg_25p_xa_pm24b1200_v0501_EB";
  //std::string histName2 = "ResMap_387742_398903_DRO_Data_Hist_NoCali_lg_nocali_cc_eg_25p_xa_pm24b1200_v0501_EE";
  //std::string histName3 = "ResMap_387742_398903_DRO_Data_Hist_NoCali_eg_25p_xa_pm24b1200_v0501_EB";
  //std::string histName4 = "ResMap_387742_398903_DRO_Data_Hist_NoCali_eg_25p_xa_pm24b1200_v0501_EE";

  //std::string histName1 = "ResMap_387742_398903_SRO_Data_Hist_NoCali_lg_nocali_cc_eg_25p_xa_pm24b1200_v0501_EB";
  //std::string histName2 = "ResMap_387742_398903_SRO_Data_Hist_NoCali_lg_nocali_cc_eg_25p_xa_pm24b1200_v0501_EE";
  //std::string histName3 = "ResMap_387742_398903_SRO_Data_Hist_NoCali_eg_25p_xa_pm24b1200_v0501_EB";
  //std::string histName4 = "ResMap_387742_398903_SRO_Data_Hist_NoCali_eg_25p_xa_pm24b1200_v0501_EE";

  //std::string histName1 = "ResMap_387742_398903_DRO_Data_Hist_eg_25p_xa_pm24b1200_v0501_EB";
  //std::string histName2 = "ResMap_387742_398903_DRO_Data_Hist_eg_25p_xa_pm24b1200_v0501_EE";
  //std::string histName3 = "ResMap_387742_398903_DRO_Data_Hist_lg_cc_eg_25p_xa_pm24b1200_v0501_EB";
  //std::string histName4 = "ResMap_387742_398903_DRO_Data_Hist_lg_cc_eg_25p_xa_pm24b1200_v0501_EE";

  //std::string histName1 = "ResMap_387742_398903_SRO_Data_Hist_eg_25p_xa_pm24b1200_v0501_EB";
  //std::string histName2 = "ResMap_387742_398903_SRO_Data_Hist_eg_25p_xa_pm24b1200_v0501_EE";
  //std::string histName3 = "ResMap_387742_398903_SRO_Data_Hist_lg_cc_eg_25p_xa_pm24b1200_v0501_EB";
  //std::string histName4 = "ResMap_387742_398903_SRO_Data_Hist_lg_cc_eg_25p_xa_pm24b1200_v0501_EE";

  //std::string histName1 = "ResMap_387742_398903_DRO_Data_Hist_UnCorr_hg_unc_eg_25p_xa_pm24b1200_v0501_EB";
  //std::string histName2 = "ResMap_387742_398903_DRO_Data_Hist_UnCorr_hg_unc_eg_25p_xa_pm24b1200_v0501_EE";
  //std::string histName3 = "ResMap_387742_398903_DRO_Data_Hist_UnCorr_lg_unc_eg_25p_xa_pm24b1200_v0501_EB";
  //std::string histName4 = "ResMap_387742_398903_DRO_Data_Hist_UnCorr_lg_unc_eg_25p_xa_pm24b1200_v0501_EE";

  //std::string histName1 = "ResMap_387742_398903_SRO_Data_Hist_UnCorr_hg_unc_eg_25p_xa_pm24b1200_v0501_EB";
  //std::string histName2 = "ResMap_387742_398903_SRO_Data_Hist_UnCorr_hg_unc_eg_25p_xa_pm24b1200_v0501_EE";
  //std::string histName3 = "ResMap_387742_398903_SRO_Data_Hist_UnCorr_lg_unc_eg_25p_xa_pm24b1200_v0501_EB";
  //std::string histName4 = "ResMap_387742_398903_SRO_Data_Hist_UnCorr_lg_unc_eg_25p_xa_pm24b1200_v0501_EE";

  //std::string histName1 = "ResMap_366365_372415_SRO_Data_Hist_NoCali_eg_23_22sept23_xa_pm24b1200_v0618_EB";
  //std::string histName2 = "ResMap_366365_372415_SRO_Data_Hist_NoCali_eg_23_22sept23_xa_pm24b1200_v0618_EE";
  //std::string histName3 = "ResMap_366365_372415_DRO_Data_Hist_NoCali_eg_23_22sept23_xa_pm24b1200_v0618_EB";
  //std::string histName4 = "ResMap_366365_372415_DRO_Data_Hist_NoCali_eg_23_22sept23_xa_pm24b1200_v0618_EE";

  //std::string histName1 = "ResMap_352319_362760_SRO_Data_Hist_NoCali_eg_22_22sept23_xa_pm24b1200_v0620_EB";
  //std::string histName2 = "ResMap_352319_362760_SRO_Data_Hist_NoCali_eg_22_22sept23_xa_pm24b1200_v0620_EE";
  //std::string histName3 = "ResMap_352319_362760_DRO_Data_Hist_NoCali_eg_22_22sept23_xa_pm24b1200_v0620_EB";
  //std::string histName4 = "ResMap_352319_362760_DRO_Data_Hist_NoCali_eg_22_22sept23_xa_pm24b1200_v0620_EE";

  //std::string histName1 = "ResMap_272760_284044_SRO_Data_Hist_eg_16UL_miniAODv2_xa_pm24b1200_v0731_EB";
  //std::string histName2 = "ResMap_272760_284044_SRO_Data_Hist_eg_16UL_miniAODv2_xa_pm24b1200_v0731_EE";
  //std::string histName3 = "ResMap_272760_284044_DRO_Data_Hist_eg_16UL_miniAODv2_xa_pm24b1200_v0731_EB";
  //std::string histName4 = "ResMap_272760_284044_DRO_Data_Hist_eg_16UL_miniAODv2_xa_pm24b1200_v0731_EE";

  //std::string histName1 = "ResMap_272760_284044_SRO_Data_Hist_eg_16UL_miniAODv2_lg_xa_pm24b1200_v0801_EB";
  //std::string histName2 = "ResMap_272760_284044_SRO_Data_Hist_eg_16UL_miniAODv2_lg_xa_pm24b1200_v0801_EE";
  //std::string histName3 = "ResMap_272760_284044_DRO_Data_Hist_eg_16UL_miniAODv2_lg_xa_pm24b1200_v0801_EB";
  //std::string histName4 = "ResMap_272760_284044_DRO_Data_Hist_eg_16UL_miniAODv2_lg_xa_pm24b1200_v0801_EE";

  //std::string histName1 = "ResMap_296398_306460_SRO_Data_Hist_eg_17UL_miniAODv2_xa_pm24b1200_v0801_EB";
  //std::string histName2 = "ResMap_296398_306460_SRO_Data_Hist_eg_17UL_miniAODv2_xa_pm24b1200_v0801_EE";
  //std::string histName3 = "ResMap_296398_306460_DRO_Data_Hist_eg_17UL_miniAODv2_xa_pm24b1200_v0801_EB";
  //std::string histName4 = "ResMap_296398_306460_DRO_Data_Hist_eg_17UL_miniAODv2_xa_pm24b1200_v0801_EE";

  //std::string histName1 = "ResMap_296398_306460_SRO_Data_Hist_eg_17UL_miniAODv2_lg_xa_pm24b1200_v0801_EB";
  //std::string histName2 = "ResMap_296398_306460_SRO_Data_Hist_eg_17UL_miniAODv2_lg_xa_pm24b1200_v0801_EE";
  //std::string histName3 = "ResMap_296398_306460_DRO_Data_Hist_eg_17UL_miniAODv2_lg_xa_pm24b1200_v0801_EB";
  //std::string histName4 = "ResMap_296398_306460_DRO_Data_Hist_eg_17UL_miniAODv2_lg_xa_pm24b1200_v0801_EE";

  //std::string histName1 = "ResMap_306461_327238_SRO_Data_Hist_eg_18UL_ABC_miniAODv2_xa_pm24b1200_v0804_EB";
  //std::string histName2 = "ResMap_306461_327238_SRO_Data_Hist_eg_18UL_ABC_miniAODv2_xa_pm24b1200_v0804_EE";
  //std::string histName3 = "ResMap_306461_327238_DRO_Data_Hist_eg_18UL_ABC_miniAODv2_xa_pm24b1200_v0804_EB";
  //std::string histName4 = "ResMap_306461_327238_DRO_Data_Hist_eg_18UL_ABC_miniAODv2_xa_pm24b1200_v0804_EE";

  //std::string histName1 = "ResMap_306461_327238_SRO_Data_Hist_eg_18UL_ABC_miniAODv2_lg_xa_pm24b1200_v0804_EB";
  //std::string histName2 = "ResMap_306461_327238_SRO_Data_Hist_eg_18UL_ABC_miniAODv2_lg_xa_pm24b1200_v0804_EE";
  //std::string histName3 = "ResMap_306461_327238_DRO_Data_Hist_eg_18UL_ABC_miniAODv2_lg_xa_pm24b1200_v0804_EB";
  //std::string histName4 = "ResMap_306461_327238_DRO_Data_Hist_eg_18UL_ABC_miniAODv2_lg_xa_pm24b1200_v0804_EE";

  //std::string histName1 = "ResMap_306461_327238_SRO_Data_Hist_eg_18UL_D_miniAODv2_xa_pm24b1200_v0802_EB";
  //std::string histName2 = "ResMap_306461_327238_SRO_Data_Hist_eg_18UL_D_miniAODv2_xa_pm24b1200_v0802_EE";
  //std::string histName3 = "ResMap_306461_327238_DRO_Data_Hist_eg_18UL_D_miniAODv2_xa_pm24b1200_v0802_EB";
  //std::string histName4 = "ResMap_306461_327238_DRO_Data_Hist_eg_18UL_D_miniAODv2_xa_pm24b1200_v0802_EE";

  //std::string histName1 = "ResMap_306461_327238_SRO_Data_Hist_eg_18UL_D_miniAODv2_lg_xa_pm24b1200_v0802_EB";
  //std::string histName2 = "ResMap_306461_327238_SRO_Data_Hist_eg_18UL_D_miniAODv2_lg_xa_pm24b1200_v0802_EE";
  //std::string histName3 = "ResMap_306461_327238_DRO_Data_Hist_eg_18UL_D_miniAODv2_lg_xa_pm24b1200_v0802_EB";
  //std::string histName4 = "ResMap_306461_327238_DRO_Data_Hist_eg_18UL_D_miniAODv2_lg_xa_pm24b1200_v0802_EE";

  //std::string histName1 = "ResMap_352319_362760_SRO_Data_Hist_eg_22_22sept23_xa_pm24b1200_v0805_EB";
  //std::string histName2 = "ResMap_352319_362760_SRO_Data_Hist_eg_22_22sept23_xa_pm24b1200_v0805_EE";
  //std::string histName3 = "ResMap_352319_362760_DRO_Data_Hist_eg_22_22sept23_xa_pm24b1200_v0805_EB";
  //std::string histName4 = "ResMap_352319_362760_DRO_Data_Hist_eg_22_22sept23_xa_pm24b1200_v0805_EE";

  //std::string histName1 = "ResMap_352319_362760_SRO_Data_Hist_eg_22_22sept23_lg_xa_pm24b1200_v0805_EB";
  //std::string histName2 = "ResMap_352319_362760_SRO_Data_Hist_eg_22_22sept23_lg_xa_pm24b1200_v0805_EE";
  //std::string histName3 = "ResMap_352319_362760_DRO_Data_Hist_eg_22_22sept23_lg_xa_pm24b1200_v0805_EB";
  //std::string histName4 = "ResMap_352319_362760_DRO_Data_Hist_eg_22_22sept23_lg_xa_pm24b1200_v0805_EE";

  //std::string histName1 = "ResMap_366365_372415_SRO_Data_Hist_eg_23_22sept23_xa_pm24b1200_v0805_EB";
  //std::string histName2 = "ResMap_366365_372415_SRO_Data_Hist_eg_23_22sept23_xa_pm24b1200_v0805_EE";
  //std::string histName3 = "ResMap_366365_372415_DRO_Data_Hist_eg_23_22sept23_xa_pm24b1200_v0805_EB";
  //std::string histName4 = "ResMap_366365_372415_DRO_Data_Hist_eg_23_22sept23_xa_pm24b1200_v0805_EE";

  //std::string histName1 = "ResMap_366365_372415_SRO_Data_Hist_eg_23_22sept23_lg_xa_pm24b1200_v0805_EB";
  //std::string histName2 = "ResMap_366365_372415_SRO_Data_Hist_eg_23_22sept23_lg_xa_pm24b1200_v0805_EE";
  //std::string histName3 = "ResMap_366365_372415_DRO_Data_Hist_eg_23_22sept23_lg_xa_pm24b1200_v0805_EB";
  //std::string histName4 = "ResMap_366365_372415_DRO_Data_Hist_eg_23_22sept23_lg_xa_pm24b1200_v0805_EE";

  //std::string histName1 = "ResMap_379412_387121_SRO_Data_Hist_eg_24_miniAODv6_xa_pm24b1200_v0808_EB";
  //std::string histName2 = "ResMap_379412_387121_SRO_Data_Hist_eg_24_miniAODv6_xa_pm24b1200_v0808_EE";
  //std::string histName3 = "ResMap_379412_387121_DRO_Data_Hist_eg_24_miniAODv6_xa_pm24b1200_v0808_EB";
  //std::string histName4 = "ResMap_379412_387121_DRO_Data_Hist_eg_24_miniAODv6_xa_pm24b1200_v0808_EE";

  //std::string histName1 = "ResMap_379412_387121_SRO_Data_Hist_eg_24_miniAODv6_lg_xa_pm24b1200_v0808_EB";
  //std::string histName2 = "ResMap_379412_387121_SRO_Data_Hist_eg_24_miniAODv6_lg_xa_pm24b1200_v0808_EE";
  //std::string histName3 = "ResMap_379412_387121_DRO_Data_Hist_eg_24_miniAODv6_lg_xa_pm24b1200_v0808_EB";
  //std::string histName4 = "ResMap_379412_387121_DRO_Data_Hist_eg_24_miniAODv6_lg_xa_pm24b1200_v0808_EE";

  //std::string histName1 = "ResMap_387742_398903_SRO_Data_Hist_UnCorr_eg_25_prompt_xa_pm24b1200_v0817_EB";
  //std::string histName2 = "ResMap_387742_398903_SRO_Data_Hist_UnCorr_eg_25_prompt_xa_pm24b1200_v0817_EE";
  //std::string histName3 = "ResMap_387742_398903_DRO_Data_Hist_UnCorr_eg_25_prompt_xa_pm24b1200_v0817_EB";
  //std::string histName4 = "ResMap_387742_398903_DRO_Data_Hist_UnCorr_eg_25_prompt_xa_pm24b1200_v0817_EE";

  //std::string histName1 = "ResMap_387742_398903_SRO_Data_Hist_UnCorr_eg_25_prompt_lg_xa_pm24b1200_v0817_EB";
  //std::string histName2 = "ResMap_387742_398903_SRO_Data_Hist_UnCorr_eg_25_prompt_lg_xa_pm24b1200_v0817_EE";
  //std::string histName3 = "ResMap_387742_398903_DRO_Data_Hist_UnCorr_eg_25_prompt_lg_xa_pm24b1200_v0817_EB";
  //std::string histName4 = "ResMap_387742_398903_DRO_Data_Hist_UnCorr_eg_25_prompt_lg_xa_pm24b1200_v0817_EE";

  //std::string histName1 = "ResMap_0_999999_SRO_Data_Hist_eg_18MC_QCD_xa_pm24b1200_v0818_EB";
  //std::string histName2 = "ResMap_0_999999_SRO_Data_Hist_eg_18MC_QCD_xa_pm24b1200_v0818_EE";
  //std::string histName3 = "ResMap_0_999999_DRO_Data_Hist_eg_18MC_QCD_xa_pm24b1200_v0818_EB";
  //std::string histName4 = "ResMap_0_999999_DRO_Data_Hist_eg_18MC_QCD_xa_pm24b1200_v0818_EE";

  //std::string histName1 = "ResMap_0_999999_SRO_Data_Hist_eg_18MC_SQCD_xa_pm24b1200_v0821_EB";
  //std::string histName2 = "ResMap_0_999999_SRO_Data_Hist_eg_18MC_SQCD_xa_pm24b1200_v0821_EE";
  //std::string histName3 = "ResMap_0_999999_DRO_Data_Hist_eg_18MC_SQCD_xa_pm24b1200_v0821_EB";
  //std::string histName4 = "ResMap_0_999999_DRO_Data_Hist_eg_18MC_SQCD_xa_pm24b1200_v0821_EE";

  std::string histName1 = "ResMap_401630_403867_SRO_Data_Hist_UnCorr_eg_26_prompt_hg_xa_pm24b1200_v0819_EB";
  std::string histName2 = "ResMap_401630_403867_SRO_Data_Hist_UnCorr_eg_26_prompt_hg_xa_pm24b1200_v0819_EE";
  std::string histName3 = "ResMap_401630_403867_DRO_Data_Hist_UnCorr_eg_26_prompt_hg_xa_pm24b1200_v0819_EB";
  std::string histName4 = "ResMap_401630_403867_DRO_Data_Hist_UnCorr_eg_26_prompt_hg_xa_pm24b1200_v0819_EE";



  //    std::string histName1 = "";
  //    std::string histName2 = "";
  //    std::string histName3 = "";
  //    std::string histName4 = "";

  //theCali.setLowEnergy( false ); // true is default and typical

  //theCali.load2DResHist( histName );
  //theCali.doResTimeFit( histName );

  // Deprecated GPR profile histograms are disabled by default. Enable only when needed:
  //theCali.setDoGPRHists(true);
  //if( not theCali.load2DResHist(histName1) || not theCali.doResTimeFit(histName1) ) return EXIT_FAILURE;
  //if( not theCali.load2DResHist(histName2) || not theCali.doResTimeFit(histName2) ) return EXIT_FAILURE;
  //if( not theCali.load2DResHist(histName3) || not theCali.doResTimeFit(histName3) ) return EXIT_FAILURE;
  //if( not theCali.load2DResHist(histName4) || not theCali.doResTimeFit(histName4) ) return EXIT_FAILURE;

  ////////////////////  use external file for fit ///////////////////////////////////////////////////////////////////////////

  ////theCali.SetXBinStr( "VARIABLE 80.0 100.0 120.0 140.0 160.0 180.0 200.0 250.0 300.0 400.0 800.0" );
  ////theCali.SetYBinStr( "CONSTANT 160 -4 4" );
  //sheCali.doResTimeFitExt( "PVTimeResNorm", "/uscms/home/jaking/nobackup/el9/CMSSW_13_3_3/src/KUCMSNtupleizer/KUCMSNtupleizer/macros/KUCMS_Data_llpana_v49_PVtime_Res_NueSCOnly_cv5_EG18D_RjrSkim_Hists_v3d.root");
  //theCali.doResTimeFitExt("ResMap_387742_398903_DRO_Data_Hist_eg_25Ep_xa_pm24b1200_v0501_EB","../macros/res2droot_eg_25p_cc_hg_xa_pm24b1200_v0501/res2dPlots_hg_eg_25Ep_xa_pm24b1200_v0501.root");
  ///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
*/

/*
  ///////////////   mean time by run   ////////////////////

  theCali.setIsCC(true);
  //theCali.setDoUnCC(true);

  // 2018 315257,325172
  // 2022 355374,362760
  // 2025 387742 398903 
  // 2026  401630 403867
  // One pass always produces uncalibrated EB/EE TT-mean histograms and also produces
  // calibrated EB/EE histograms when complete calibration maps are available.
  //if( not theCali.plotMeanRunTimeEGR(inputfilename,387742,398903) ) return EXIT_FAILURE;
  //if( not theCali.plotMeanRunTimeEGR(inputfilename,315257,325172) ) return EXIT_FAILURE;
  //if( not theCali.plotMeanRunTimeEGR(inputfilename,355374,362760) ) return EXIT_FAILURE;
  //if( not theCali.plotMeanRunTimeEGR(inputfilename,387742,398903) ) return EXIT_FAILURE;
  if( not theCali.plotMeanRunTimeEGR(inputfilename,401630,403867) ) return EXIT_FAILURE;

  ////theCali.makeTTDiffMaps();// make trigger tower diffrence maps

*/

  /////////////////////// TT drift maps //////////////////////////////

  //theCali.makeTTDriftMaps( "r2_ul18", 315257, 325172 );
  //theCali.makeTTDriftMaps( "r2_ul18", 315000, 318000 );

  /////////////////////////////////////////////////////////////////////
  //-------------------------------------------------------------------

  std::cout << " -- Thats All Folks !!!!!!!!! " << std::endl;

  return 0;

}//<<>>int main ( int argc, char *argv[] )
