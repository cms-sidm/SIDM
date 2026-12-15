# Copy an event range of one MiniAOD file, e.g. to split an input that is too large for the condor input sandbox:
#   cmsRun copy_events_cfg.py inputFiles=<local file> outputFile=file:<part>.root skip=N max=M   (max=-1: to the end)
import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing
o = VarParsing("analysis")
o.register("skip", 0, VarParsing.multiplicity.singleton, VarParsing.varType.int, "events to skip")
o.register("max", -1, VarParsing.multiplicity.singleton, VarParsing.varType.int, "events to copy")
o.parseArguments()
if len(o.inputFiles) != 1:
    raise SystemExit("copy_events_cfg.py takes exactly one input file")
process = cms.Process("COPY")
process.source = cms.Source("PoolSource", fileNames=cms.untracked.vstring("file:" + o.inputFiles[0]),
                            skipEvents=cms.untracked.uint32(o.skip))
process.maxEvents.input = o.max
process.out = cms.OutputModule("PoolOutputModule", fileName=cms.untracked.string(o.outputFile),
                               fastCloning=cms.untracked.bool(True))
process.e = cms.EndPath(process.out)
