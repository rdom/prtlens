#include "PrtSteppingAction.h"

#include "G4Step.hh"
#include "G4Track.hh"
#include "G4OpticalPhoton.hh"

#include "G4Event.hh"
#include "G4Run.hh"
#include "G4SystemOfUnits.hh"
#include <cmath>
#include "G4RunManager.hh"
#include "G4PhysicalConstants.hh"

#include "G4TrackingManager.hh"
#include "PrtManager.h"

PrtSteppingAction::PrtSteppingAction()
: G4UserSteppingAction()
{ 
  fScintillationCounter = 0;
  fCerenkovCounter      = 0;
  fEventNumber = -1;
}

PrtSteppingAction::~PrtSteppingAction(){ }


void PrtSteppingAction::UserSteppingAction(const G4Step* step)
{
  G4Track* track = step->GetTrack();

  if(track->GetCurrentStepNumber()>50000 || track->GetTrackLength() > 10000) {
    track->SetTrackStatus(fStopAndKill);
  }

  // Imran Hossain: score unsmeared internal/camera crossings without an internal slab.
  auto manager = PrtManager::Instance();
  if (manager->Relay().enabled && track->GetDefinition() == G4OpticalPhoton::Definition()) {
    const auto& relay = manager->Relay();
    const auto pre = step->GetPreStepPoint();
    const auto post = step->GetPostStepPoint();
    const auto start = pre->GetPosition();
    const auto end = post->GetPosition();
    const double planes[] = {manager->GetBeamZ(), relay.cameraZ};
    for (int plane = 0; plane < 2; ++plane) {
      const double z = planes[plane];
      if (!(start.z() < z && end.z() >= z)) continue;
      const double fraction = (z - start.z()) / (end.z() - start.z());
      const auto position = start + fraction * (end - start);
      const double halfX = plane == 0 ? 100 : relay.cameraHalfX;
      const double halfY = plane == 0 ? 100 : relay.cameraHalfY;
      if (std::abs(position.x()) >= halfX || std::abs(position.y()) >= halfY) continue;
      if (plane == 0 && pre->GetPhysicalVolume()->GetName() != "wTank") continue;
      const auto direction = pre->GetMomentumDirection();
      const double time = pre->GetGlobalTime() + fraction * (post->GetGlobalTime() - pre->GetGlobalTime());
      const auto runManager = G4RunManager::GetRunManager();
      manager->RecordBeamCrossing(runManager->GetCurrentRun()->GetRunID(),
        runManager->GetCurrentEvent()->GetEventID(), track->GetTrackID(), track->GetParentID(), plane,
        TVector3(position.x()/mm, position.y()/mm, z/mm),
        TVector3(direction.x(), direction.y(), direction.z()), time/ns,
        h_Planck*c_light/pre->GetKineticEnergy()/nm);
      if (plane == 1) track->SetTrackStatus(fStopAndKill);
    }
  }

  if(!manager->Relay().enabled && step->GetPreStepPoint()->GetPhysicalVolume()->GetName()=="wPixel") {
    track->SetTrackStatus(fStopAndKill);
  }  
}

