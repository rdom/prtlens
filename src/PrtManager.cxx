#include "TInterpreter.h"
#include "G4String.hh"
#include "G4SystemOfUnits.hh"

#include "PrtManager.h"
#include "PrtHit.h"
#include "PrtLutNode.h"
#include "TObjString.h"

PrtManager * PrtManager::fInstance= NULL;

PrtManager::PrtManager(G4String outfile, G4int runtype){
  TString filename = outfile.c_str();
  fOutName = filename; 
  fOutName = fOutName.Remove(fOutName.Last('.'));
  fRunType = runtype;
  
  if(fRunType!=2 && fRunType!=3) fRootFile = new TFile(filename,"RECREATE");

  fEvent = new PrtEvent();
  if(fRunType==0 || fRunType==6){
    fTree = new TTree("data","Prototype hits tree");
    fTree->Branch("PrtEvent", "PrtEvent", &fEvent, 64000, 2);
  }

  if(fRunType==1 || fRunType==5 || fRunType==11){
    fLut = new TClonesArray("PrtLutNode");
    fTree = new TTree("prtlut","Look-up table for the geometrical reconstruction.");
    fTree->Branch("LUT",&fLut,256000,2);    
    TClonesArray &fLuta = *fLut; 
    for (Long64_t n=0; n<15*64; n++) {
      new((fLuta)[n]) PrtLutNode(n);
    }    
  }
  
  fEvents = 0;
  fPhysList = 0;
  fParticle = 0;
  fStudy = 0;
  fMomentum = TVector3(0,0,0);
  fGeometry = 3;
  fAngle = 0;
  fPhi = 0;
  fRadiator=1;
  fRadiatorL=0;
  fRadiatorW=0;
  fRadiatorH=0;
  fShift = 150;
  fTest1 = 0;
  fTest2 = 0;
  fTest3 = 0;
  fLens = 0;
  fMcpLayout = 2014;
  fBeamDimension = 0;
  fBeamDivergence = 0;

  fPrismStepX=0;
  fPrismStepY=0;
  fRStepX=0;
  fRStepY=0;
  fLStepX=0;
  fLStepY=0;
  fBeamX=0;
  fBeamY=0;
  fBeamZ=-1;
  fTime=0;
  fTimeRes=0.2;
  fInfo="";
  fMix=0;

  fnX1 = TVector3(1,0,0);   
  fnY1 = TVector3( 0,1,0);
  fCriticalAngle = asin(1.00028/1.47125);
  
  std::cout<<"PrtManager has been successfully initialized. " <<std::endl;
}

PrtManager* PrtManager::Instance(G4String outfile, G4int runtype){
  if ( !fInstance){
    std::cout<<"Info in (PrtManager::Instance): Making a new instance. "<<std::endl;
    fInstance = new PrtManager(outfile, runtype);
  }
  return fInstance;
}

void PrtManager::AddEvent(PrtEvent event){
  // Imran Hossain: reset relay crossing deduplication at each event.
  fBeamSeen.clear();
  if(fRunType==0 || fRunType==6){
    fEvent = new PrtEvent(event);
    fEvent->SetType(1);
    fEvent->SetPhysList(fPhysList);
    //    fEvent->SetAngle((180*deg-fAngle)/deg);
    fEvent->SetAngle(fAngle);
    fEvent->SetPhi(fPhi);
    
    //fEvent->SetRadiatorL(fRadiatorL);
    //fEvent->SetRadiatorW(fRadiatorW);
    //fEvent->SetRadiatorH(fRadiatorH);
    fEvent->SetParticle(fParticle);
    fEvent->SetMomentum(0.001*fMomentum);
    fEvent->SetGeometry(fGeometry);
    fEvent->SetLens(fLens);
    fEvent->SetTest1(fTest1);
    fEvent->SetTest2(fTest2);
    fEvent->SetPrismStepX(fPrismStepX);
    fEvent->SetPrismStepY(fPrismStepY);
    fEvent->SetBeamX(fBeamX);
    fEvent->SetBeamY(fBeamY);
    fEvent->SetBeamZ(fBeamZ);
    fEvent->SetTimeRes(fTimeRes);
    fEvent->SetTime(fTime);
    fEvent->SetInfo(fInfo);
  }
}


void PrtManager::AddHit(PrtHit hit, TVector3 localpos, TVector3 digipos, TVector3 position, TVector3 vertex){
  if(fRunType==0 || fRunType==6){
    if(fEvent){
      fEvent->SetPosition(position);
      fEvent->AddHit(hit);
    }else{
      std::cout<<"Event does not exist. Create it first. "<<std::endl;
    }
  }
  
  if(fRunType==1 || fRunType==5 || fRunType==11){
    if(fMomentum.Angle(fnX1) > fCriticalAngle && fMomentum.Angle(fnY1) > fCriticalAngle){
      Int_t ch = hit.GetChannel();
      Double_t time = hit.GetLeadTime();
      if(fRunType==11) time -= fTime;      
      ((PrtLutNode*)(fLut->At(ch)))->
	AddEntry(ch, fMomentum, hit.GetPathInPrizm(),
		 hit.GetNreflectionsInPrizm(),
		 time,localpos,digipos,0,vertex);
    }
  }
}

void PrtManager::Fill(){
  if(fRunType==0 || fRunType==6){
    fTree->Fill();
    fEvent->Clear();
  }
}

void PrtManager::FillLut(){
  if(fRunType==1 || fRunType==5 || fRunType==11) fTree->Fill();
}

// Imran Hossain: preserve reference profile schema and camera-only legacy event output.
void PrtManager::InitializeBeamProfiles(const std::string& commandLine) {
  if (!fRelay.enabled) return;
  fRootFile->cd();
  TObjString(fRelay.Json(fBeamZ).c_str()).Write("relay_config");
  TObjString(commandLine.c_str()).Write("command_line");
  fBeamTree = new TTree("beam_profiles", "First forward crossings: plane 0 internal, 1 camera; mm, ns, nm");
  fBeamTree->Branch("run", &fProfileRun, "run/I");
  fBeamTree->Branch("event", &fProfileEvent, "event/I");
  fBeamTree->Branch("track", &fProfileTrack, "track/I");
  fBeamTree->Branch("parent", &fProfileParent, "parent/I");
  fBeamTree->Branch("plane", &fProfilePlane, "plane/I");
  fBeamTree->Branch("x", &fProfileX, "x/D");
  fBeamTree->Branch("y", &fProfileY, "y/D");
  fBeamTree->Branch("z", &fProfileZ, "z/D");
  fBeamTree->Branch("dx", &fProfileDX, "dx/D");
  fBeamTree->Branch("dy", &fProfileDY, "dy/D");
  fBeamTree->Branch("dz", &fProfileDZ, "dz/D");
  fBeamTree->Branch("time_ns", &fProfileTime, "time_ns/D");
  fBeamTree->Branch("wavelength_nm", &fProfileWavelength, "wavelength_nm/D");
}

void PrtManager::RecordBeamCrossing(int run, int event, int track, int parent, int plane,
                                  const TVector3& position, const TVector3& direction,
                                  double time, double wavelength) {
  if (!fBeamTree || !fBeamSeen.emplace(run, event, track, plane).second) return;
  fProfileRun = run; fProfileEvent = event; fProfileTrack = track;
  fProfileParent = parent; fProfilePlane = plane;
  fProfileX = position.X(); fProfileY = position.Y(); fProfileZ = position.Z();
  fProfileDX = direction.X(); fProfileDY = direction.Y(); fProfileDZ = direction.Z();
  fProfileTime = time; fProfileWavelength = wavelength;
  fBeamTree->Fill();
  // Keep the traditional event tree camera-only so existing analyses do not mix planes.
  if (plane == 1) {
    PrtHit hit;
    hit.SetPosition(position);
    hit.SetType(1);
    hit.SetParticleId(track);
    hit.SetParentParticleId(parent);
    hit.SetLeadTime(time);
    hit.SetTotTime(wavelength);
    fEvent->AddHit(hit);
  }
}
