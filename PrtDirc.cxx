// simulation software for the Panda Barrel DIRC prototype
// contact: r.dzhygadlo@gsi.de

#ifdef G4MULTITHREADED
#include "G4MTRunManager.hh"
#else
#include "G4RunManager.hh"
#endif

#include "G4UImanager.hh"
#include "TROOT.h"

#include "PrtPhysicsList.h"
#include "PrtDetectorConstruction.h"

#include "PrtActionInitialization.h"
#include "time.h"

#include "G4VisExecutive.hh"
#include "G4UIExecutive.hh"

#include "TApplication.h"

#include "PrtManager.h"
#include "PrtLutReco.h"
#include <iomanip>
#include <sstream>
#include <stdexcept>

namespace {
  void PrintUsage() {
    G4cerr<<"prtlens [OPTION] [ARGUMENT] ... [OPTION] [ARGUMENT]"<<G4endl;
    G4cerr<<"-l 12: three-layer sapphire lens, external physical achromat and camera"<<G4endl;
    G4cerr<<"see README.md"<<G4endl;
  }
}

int main(int argc,char** argv)
{
  // Imran Hossain: validate option/value pairs before indexing, and save the relay command.
  if ((argc - 1) % 2 != 0) {
    PrintUsage();
    return 1;
  }
  for (G4int i=1; i<argc; i+=2) std::cout << argv[i] << "  " << argv[i+1] << std::endl;
  std::ostringstream commandLine;
  for (int i=0; i<argc; ++i) commandLine << std::quoted(std::string(argv[i])) << " ";

#ifdef G4MULTITHREADED
  G4int nThreads = 1;
#endif
  TApplication theApp("App", 0, 0);

  G4String macro,radiator, physlist,session,testVal1,testVal2,testVal3,
    prismStepX,prismStepY,timeRes,lutfile,mcpLayout
    ,geometry("1")
    ,outfile("focalplane.root")
    ,beamZ("200")
    ,beamX("0")
    ,beamY("0")
    ,beamDimension("1")
    ,beamDivergence("0")
    ,lensId("3")
    ,particle("opticalphoton")
    ,geomAng("0")
    ,geomPhi("0")
    ,momentum("2 eV")
    ,infile("focalplane.root");
  G4int events(1),firstevent(0), runtype(6), study(0), verbose(0),batchmode(0);

  // Imran Hossain: resolve the physical relay in fixed laboratory coordinates.
  PrtRelayConfig relay;
  G4String visMacro("../vis.mac"), postMacro;
  bool geometrySpecified = false, relaySpecified = false, relayOptionSpecified = false;
  bool relayZSpecified = false, cameraZSpecified = false;
  bool tankExitSpecified = false, visSpecified = false;
  G4long myseed = 345354;
  try {
  for ( G4int i=1; i<argc; i=i+2 ) {
    if ( G4String(argv[i]) == "-seed" ) myseed    = atol(argv[i+1]);
    else if ( G4String(argv[i]) == "-o" ) outfile   = argv[i+1];
    else if ( G4String(argv[i]) == "-i" ) infile    = argv[i+1];

    else if ( G4String(argv[i]) == "-g" ) { geometry = argv[i+1]; geometrySpecified = true; }
    else if ( G4String(argv[i]) == "-l" ) lensId    = argv[i+1];
    else if ( G4String(argv[i]) == "-theta" ) geomAng   = argv[i+1];
    else if ( G4String(argv[i]) == "-phi" ) geomPhi   = argv[i+1];

    else if ( G4String(argv[i]) == "-p" ) particle  = argv[i+1];
    else if ( G4String(argv[i]) == "-m" ) momentum  = argv[i+1];
    else if ( G4String(argv[i]) == "-beamx" ) beamX  = argv[i+1];
    else if ( G4String(argv[i]) == "-beamy" ) beamY  = argv[i+1];
    else if ( G4String(argv[i]) == "-s" ) beamDimension  = argv[i+1];
    else if ( G4String(argv[i]) == "-d" ) beamDivergence  = argv[i+1];
    else if ( G4String(argv[i]) == "-e" ) events    = atoi(argv[i+1]);

    else if ( G4String(argv[i]) == "-z" ) beamZ    = argv[i+1];
    else if ( G4String(argv[i]) == "-b" ) batchmode = atoi(argv[i+1]);
    
    else if ( G4String(argv[i]) == "-u" ) lutfile   = argv[i+1];
    else if ( G4String(argv[i]) == "-h" ) radiator  = argv[i+1];
    else if ( G4String(argv[i]) == "-f" ) firstevent= atoi(argv[i+1]);
    else if ( G4String(argv[i]) == "-w" ) physlist  = argv[i+1];
    else if ( G4String(argv[i]) == "-r" ) runtype   = atoi(argv[i+1]);
    else if ( G4String(argv[i]) == "-study" ) study   = atoi(argv[i+1]);
    else if ( G4String(argv[i]) == "-c" ) mcpLayout = argv[i+1];
    else if ( G4String(argv[i]) == "-t1" ) testVal1   = argv[i+1];
    else if ( G4String(argv[i]) == "-t2" ) testVal2   = argv[i+1];
    else if ( G4String(argv[i]) == "-t3" ) testVal3   = argv[i+1];
    else if ( G4String(argv[i]) == "-gsx" ) prismStepX   = argv[i+1];
    else if ( G4String(argv[i]) == "-gsy" ) prismStepY   = argv[i+1];
    else if ( G4String(argv[i]) == "-tr" ) timeRes  = argv[i+1];
    else if ( G4String(argv[i]) == "-v" ) verbose   = atoi(argv[i+1]);
#ifdef G4MULTITHREADED
    else if ( G4String(argv[i]) == "-t" ) {
      nThreads = G4UIcommand::ConvertToInt(argv[i+1]);
    }
#endif
    else if (G4String(argv[i]) == "-macro") macro = argv[i+1];
    else if (G4String(argv[i]) == "-vis") { visMacro = argv[i+1]; visSpecified = true; }
    else if (G4String(argv[i]) == "-postmacro") postMacro = argv[i+1];
    else if (relay.SetOption(argv[i], argv[i+1])) {
      relayOptionSpecified = true;
      const G4String option = argv[i];
      if (option == "-relay") relaySpecified = true;
      else if (option == "-relay-z") relayZSpecified = true;
      else if (option == "-camera-z") cameraZSpecified = true;
      else if (option == "-tank-exit") tankExitSpecified = true;
    }
    else {
      PrintUsage();
      return 1;
    }
  }
  if (atoi(lensId) == 12) {
    if (relaySpecified && !relay.enabled)
      throw std::invalid_argument("-l 12 includes the external relay; -relay 0 is incompatible");
    relay.enabled = true;
    if (!geometrySpecified) geometry = "2";
    if (!tankExitSpecified) relay.tankExit = atof(beamZ) + 80;
    if (!cameraZSpecified) relay.cameraZ = relay.tankExit + 254;
    if (!relayZSpecified) relay.z = 0.5*(atof(beamZ) + relay.cameraZ);
    if (!visSpecified) visMacro = "relay_vis.mac";
  } else if (relayOptionSpecified) {
    throw std::invalid_argument("Physical relay options require -l 12 in this project");
  }
  relay.Validate(atof(beamZ), atoi(lensId), atoi(geometry), runtype);
  } catch (const std::exception& error) {
    G4cerr << "Configuration error: " << error.what() << G4endl;
    return 1;
  }
  if(outfile=="") outfile = "focalplane.root";
  		   
  if(batchmode) gROOT->SetBatch(kTRUE);
  
  PrtManager::Instance(outfile,runtype);
  PrtManager::Instance()->Relay() = relay;
  PrtManager::Instance()->SetEvents(events);
  PrtManager::Instance()->SetStudy(study);

  if(physlist.size()) PrtManager::Instance()->SetPhysList(atoi(physlist));
  if(geometry.size()) PrtManager::Instance()->SetGeometry(atoi(geometry));
  if(radiator.size()) PrtManager::Instance()->SetRadiator(atoi(radiator));
  if(lensId.size())   PrtManager::Instance()->SetLens(atoi(lensId));
  if(mcpLayout.size())PrtManager::Instance()->SetMcpLayout(atoi(mcpLayout));
  if(beamDimension.size())   PrtManager::Instance()->SetBeamDimension(atof(beamDimension));
  if(beamDivergence.size())   PrtManager::Instance()->SetBeamDivergence(atof(beamDivergence));
  if(testVal1.size())   PrtManager::Instance()->SetShift(atof(testVal1));
  if(testVal1.size())   PrtManager::Instance()->SetTest1(atof(testVal1));
  if(testVal2.size())   PrtManager::Instance()->SetTest2(atof(testVal2));
  if(testVal3.size())   PrtManager::Instance()->SetTest3(atof(testVal3));
  if(geomAng.size())   PrtManager::Instance()->SetAngle(atof(geomAng));
  if(geomPhi.size())   PrtManager::Instance()->SetPhi(atof(geomPhi));
  if(prismStepX.size())   PrtManager::Instance()->SetPrismStepX(atof(prismStepX));
  if(prismStepY.size())   PrtManager::Instance()->SetPrismStepY(atof(prismStepY));
  if(beamX.size())   PrtManager::Instance()->SetBeamX(atof(beamX));
  if(beamY.size())   PrtManager::Instance()->SetBeamY(atof(beamY));
  if(beamZ.size())   PrtManager::Instance()->SetBeamZ(atof(beamZ));
  if(timeRes.size())   PrtManager::Instance()->SetTimeRes(atof(timeRes));

  if(runtype == 2 || runtype == 3 || runtype == 4){
    PrtLutReco * reco = new PrtLutReco(infile.c_str(),lutfile.c_str(),verbose); 
    reco->Run(firstevent, events);
    return 0;
  }

  // Choose the Random engine
  G4Random::setTheEngine(new CLHEP::RanecuEngine);

  G4RunManager *runManager = new G4RunManager;

  std::cout<<"SEED "<<myseed <<std::endl;
  G4Random::setTheSeed(myseed);

  
  // Detector construction
  runManager->SetUserInitialization(new PrtDetectorConstruction());
  // Physics list
  runManager->SetUserInitialization(new PrtPhysicsList());
  // User action initialization
  runManager->SetUserInitialization(new PrtActionInitialization(outfile));
  // Initialize G4 kernel
  runManager->Initialize();
  // Imran Hossain: record the resolved layout and both beam profiles for lens 12.
  if (relay.enabled) {
    PrtManager::Instance()->AddInfo(relay.Json(atof(beamZ)).c_str());
    PrtManager::Instance()->InitializeBeamProfiles(commandLine.str());
    G4cout << "Relay configuration: " << relay.Json(atof(beamZ)) << G4endl;
  }

  G4VisManager* visManager = new G4VisExecutive;
  visManager->Initialize();

  // Get the pointer to the User Interface manager
  G4UImanager* UImanager = G4UImanager::GetUIpointer();

  // Imran Hossain: relay builds use local macro copies; retain the legacy macro path.
  UImanager->ApplyCommand(relay.enabled ? "/control/execute prt.mac" : "/control/execute ../prt.mac");

  if ( particle.size() ) {
    int pdgid = 0;
    if(particle=="mix_pip") PrtManager::Instance()->SetMix(1);
    else if(particle=="mix_pik") PrtManager::Instance()->SetMix(2);
    else{
      G4String command = "/gun/particle ";
      UImanager->ApplyCommand(command+particle);
      if(particle=="proton") pdgid = 2212;
      if(particle=="pi+") pdgid = 211;
      if(particle=="pi0") pdgid = 111;
      if(particle=="kaon+") pdgid = 321;
      if(particle=="kaon-") pdgid = -321;
      if(particle=="mu-") pdgid = 13;
      if(particle=="e-") pdgid = 11;
    }    
    PrtManager::Instance()->SetParticle(pdgid);
  }

  if(momentum.size()) UImanager->ApplyCommand( "/gun/momentumAmp "+momentum);

  if (macro.size()) UImanager->ApplyCommand("/control/execute " + macro);

  if(batchmode){
    // batch mode
    UImanager->ApplyCommand("/run/beamOn 1");
    if (postMacro.size()) UImanager->ApplyCommand("/control/execute " + postMacro);
  }else{
    // UI session for interactive mode
    G4UIExecutive * ui = new G4UIExecutive(argc,argv,"Qt");
    // Imran Hossain: lens 12 uses the lens-3 display settings with a camera filter.
    UImanager->ApplyCommand("/control/execute " + visMacro);
    if (relay.enabled && !visSpecified) {
      // Frame the longer lens-12 bench from source to camera.
      UImanager->ApplyCommand("/vis/viewer/set/targetPoint 0 0 " +
                             std::to_string(0.5*(relay.sourceZ + relay.cameraZ)) + " mm");
    }
    if (ui->IsGUI()) UImanager->ApplyCommand("/control/execute gui.mac");
    UImanager->ApplyCommand("/run/beamOn 1");
    if (postMacro.size()) UImanager->ApplyCommand("/control/execute " + postMacro);
    ui->SessionStart();
    delete ui;
  }

  delete visManager;
  delete runManager;

  return 0;
}

