# pylint: disable=import-error  # CMSSW_10_6_29 (cmsRun) modules
"""Run PairRefit on AODSIM files of the 2018 signal (CMSSW_10_6_29): inputFiles=... out=pairs.txt"""
import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing
o = VarParsing('analysis')
o.register('out', 'pairs.txt', VarParsing.multiplicity.singleton, VarParsing.varType.string, '')
o.parseArguments()
from Configuration.Eras.Era_Run2_2018_cff import Run2_2018
process = cms.Process('REFIT', Run2_2018)
process.load('FWCore.MessageService.MessageLogger_cfi')
process.MessageLogger.cerr.FwkReport.reportEvery = 1000
process.load('Configuration.StandardSequences.GeometryRecoDB_cff')
process.load('Configuration.StandardSequences.MagneticField_cff')
process.load('Configuration.StandardSequences.FrontierConditions_GlobalTag_cff')
from Configuration.AlCa.GlobalTag import GlobalTag
process.GlobalTag = GlobalTag(process.GlobalTag, '106X_upgrade2018_realistic_v16_L1v1', '')
process.load('TrackingTools.TransientTrack.TransientTrackBuilder_cfi')
process.source = cms.Source('PoolSource', fileNames=cms.untracked.vstring(o.inputFiles))
process.maxEvents = cms.untracked.PSet(input=cms.untracked.int32(o.maxEvents))
process.r = cms.EDAnalyzer('PairRefit', out=cms.string(o.out))
process.p = cms.Path(process.r)
