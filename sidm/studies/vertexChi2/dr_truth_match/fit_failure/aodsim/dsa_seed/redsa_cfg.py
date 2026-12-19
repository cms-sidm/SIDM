"""Re-run the displaced standalone muon reconstruction from the AOD segments (CMSSW_10_6_29, 2018 UL MC).

Producers (all from the stock 10_6 configuration, RecoMuon/Configuration/python/RecoMuonPPonly_cff.py):
  reDsaSeeds  = displacedMuonSeeds (CosmicMuonSeedGenerator, ForcePointDown False)   -- nominal DSA seeds
  reDsa       = displacedStandAloneMuons fed with reDsaSeeds                          -- closure vs stored DSA
  reStdSeeds  = ancientMuonSeed (standard SA seeds, pT from segment-direction parametrisation)
  reDsaStdSeed= displacedStandAloneMuons configuration fed with reStdSeeds            -- seed swap (intervention)
  reDsaSeedRefit = displacedStandAloneMuons with DoSeedRefit = True on reDsaSeeds     -- second variant
usage: cmsRun redsa_cfg.py inputFiles=... outputFile=... maxEvents=N
"""
# pylint: disable=import-error  # CMSSW_10_6_29 (FWLite, cmsRun) modules
import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing
from Configuration.Eras.Era_Run2_2018_cff import Run2_2018

opt = VarParsing("analysis")
opt.parseArguments()

process = cms.Process("REDSA", Run2_2018)
process.load("Configuration.StandardSequences.Services_cff")
process.load("FWCore.MessageService.MessageLogger_cfi")
process.MessageLogger.cerr.FwkReport.reportEvery = 500
process.load("Configuration.StandardSequences.GeometryRecoDB_cff")
process.load("Configuration.StandardSequences.MagneticField_cff")
process.load("Configuration.StandardSequences.FrontierConditions_GlobalTag_cff")
process.load("Configuration.StandardSequences.Reconstruction_cff")
from Configuration.AlCa.GlobalTag import GlobalTag
process.GlobalTag = GlobalTag(process.GlobalTag, "106X_upgrade2018_realistic_v11_L1v1", "")

process.source = cms.Source("PoolSource", fileNames=cms.untracked.vstring(opt.inputFiles))
process.maxEvents = cms.untracked.PSet(input=cms.untracked.int32(opt.maxEvents))
process.options = cms.untracked.PSet(wantSummary=cms.untracked.bool(False))

process.reDsaSeeds = process.displacedMuonSeeds.clone()
process.reDsa = process.displacedStandAloneMuons.clone(InputObjects="reDsaSeeds")
process.reStdSeeds = process.ancientMuonSeed.clone()
process.reDsaStdSeed = process.displacedStandAloneMuons.clone(InputObjects="reStdSeeds")
process.reDsaSeedRefit = process.displacedStandAloneMuons.clone(InputObjects="reDsaSeeds")
process.reDsaSeedRefit.STATrajBuilderParameters.DoSeedRefit = True

process.p = cms.Path(process.reDsaSeeds + process.reDsa + process.reStdSeeds + process.reDsaStdSeed
                     + process.reDsaSeedRefit)
process.out = cms.OutputModule("PoolOutputModule", fileName=cms.untracked.string(opt.outputFile),
    outputCommands=cms.untracked.vstring(
        "drop *",
        "keep *_re*_*_REDSA",
        "keep recoGenParticles_genParticles__*",
        "keep recoTracks_displacedStandAloneMuons__*",
        "keep recoTrackExtras_displacedStandAloneMuons__*",
        "keep recoTracks_standAloneMuons_*_*",
    ))
process.e = cms.EndPath(process.out)
