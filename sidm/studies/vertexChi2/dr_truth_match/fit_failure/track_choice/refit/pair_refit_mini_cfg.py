# pylint: disable=import-error  # CMSSW_16_0_10 (cmsRun) modules
"""Run PairRefitMini on MINIAODSIM files of the 2024 signal (CMSSW_16_0_10): inputFiles=... out=pairs.txt"""
import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing
o = VarParsing('analysis')
o.register('out', 'pairs.txt', VarParsing.multiplicity.singleton, VarParsing.varType.string, '')
o.parseArguments()
from Configuration.Eras.Era_Run3_2024_cff import Run3_2024
process = cms.Process('REFIT', Run3_2024)
process.load('FWCore.MessageService.MessageLogger_cfi')
process.MessageLogger.cerr.FwkReport.reportEvery = 1000
process.load('Configuration.StandardSequences.GeometryRecoDB_cff')
process.load('Configuration.StandardSequences.MagneticField_cff')
process.load('Configuration.StandardSequences.FrontierConditions_GlobalTag_cff')
from Configuration.AlCa.GlobalTag import GlobalTag
process.GlobalTag = GlobalTag(process.GlobalTag, 'auto:phase1_2024_realistic', '')
process.load('TrackingTools.TransientTrack.TransientTrackBuilder_cfi')
process.source = cms.Source('PoolSource', fileNames=cms.untracked.vstring(o.inputFiles), duplicateCheckMode=cms.untracked.string('noDuplicateCheck'))
process.maxEvents = cms.untracked.PSet(input=cms.untracked.int32(o.maxEvents))
process.r = cms.EDAnalyzer('PairRefitMini', out=cms.string(o.out))
process.p = cms.Path(process.r)
