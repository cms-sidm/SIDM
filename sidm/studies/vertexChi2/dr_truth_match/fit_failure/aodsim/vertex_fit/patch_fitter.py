import sys
base = sys.argv[1]  # CMSSW src dir
def rep(path, old, new, count=1):
    s = open(path).read()
    n = s.count(old)
    assert n == count, (path, old[:60], n)
    s = s.replace(old, new)
    open(path, 'w').write(s)
svf = base + '/RecoVertex/VertexTools/src/SequentialVertexFitter.cc'
rep(svf, '#include "FWCore/MessageLogger/interface/MessageLogger.h"\n',
    '#include "FWCore/MessageLogger/interface/MessageLogger.h"\n#include "RecoVertex/VertexTools/interface/SVFDebug.h"\n#include <limits>\n')
rep(svf, '  GlobalPoint linP = theLinP->getLinearizationPoint(tracks);\n  if (!insideTrackerBounds(linP)) linP = GlobalPoint(0,0,0);\n',
    '  GlobalPoint linP = theLinP->getLinearizationPoint(tracks);\n'
    '  { auto& d = svfdebug::info(); d.linX = linP.x(); d.linY = linP.y(); d.linZ = linP.z(); d.linOutside = insideTrackerBounds(linP) ? 0 : 1; }\n'
    '  if (!insideTrackerBounds(linP)) linP = GlobalPoint(0,0,0);\n')
rep(svf, '    for (typename std::vector<RefCountedVertexTrack>::const_iterator i \n',
    '    svfdebug::updCode() = 0;\n    for (typename std::vector<RefCountedVertexTrack>::const_iterator i \n')
rep(svf, '    if (!validVertex) {\n',
    '    { svfdebug::Step s; s.updCode = svfdebug::updCode(); s.shiftT = -1.f; s.shift3 = -1.f;\n'
    '      if (!fVertex.isValid()) { s.status = 1; s.x = s.y = s.z = std::numeric_limits<float>::quiet_NaN(); }\n'
    '      else { s.x = fVertex.position().x(); s.y = fVertex.position().y(); s.z = fVertex.position().z();\n'
    '             s.status = validVertex ? 0 : (hasNan(fVertex.position()) ? 2 : 3); }\n'
    '      svfdebug::info().steps.push_back(s); }\n'
    '    if (!validVertex) {\n')
rep(svf, '    newPosition = fVertex.position();\n',
    '    newPosition = fVertex.position();\n    svfdebug::info().steps.back().shiftT = (previousPosition - newPosition).transverse();\n    svfdebug::info().steps.back().shift3 = (previousPosition - newPosition).mag();\n')
rep(svf, '(((previousPosition - newPosition).transverse() > theMaxShift) ||',
    '(((svfdebug::shift3D() ? (previousPosition - newPosition).mag() : (previousPosition - newPosition).transverse()) > theMaxShift) ||')
rep(svf, '  if (!validVertex) {\n    LogDebug',
    '  { auto& d = svfdebug::info(); d.nSteps = step;\n'
    '    if (!validVertex) d.reason = d.steps.empty() ? 9 : d.steps.back().status;\n'
    '    else if (step >= theMaxStep) d.reason = 4; else d.reason = 0; }\n'
    '  if (!validVertex) {\n    LogDebug')
rep(svf, '  returnVertex = theSmoother->smooth(returnVertex);\n',
    '  returnVertex = theSmoother->smooth(returnVertex);\n  svfdebug::info().smoothedValid = returnVertex.isValid() ? 1 : 0;\n')
kvu = base + '/RecoVertex/KalmanVertexFit/src/KalmanVertexUpdator.cc'
rep(kvu, '#include "DataFormats/Math/interface/invertPosDefMatrix.h"\n',
    '#include "DataFormats/Math/interface/invertPosDefMatrix.h"\n#include "RecoVertex/VertexTools/interface/SVFDebug.h"\n')
rep(kvu, '  if (!linearizedTrack->isValid())\n    return VertexState();\n',
    '  if (!linearizedTrack->isValid()) {\n    svfdebug::updCode() = 1; return VertexState(); }\n')
rep(kvu, 'predictedState error matrix inversion failed. An invalid vertex will be returned.";\n    return VertexState();\n',
    'predictedState error matrix inversion failed. An invalid vertex will be returned.";\n    svfdebug::updCode() = 2; return VertexState();\n')
rep(kvu, 'S matrix inversion failed. An invalid vertex will be returned.";\n    return VertexState();\n',
    'S matrix inversion failed. An invalid vertex will be returned.";\n    svfdebug::updCode() = 3; return VertexState();\n')
rep(kvu, '    return std::pair <bool, double> ( false, -1. );\n',
    '    { svfdebug::updCode() = 11; return std::pair <bool, double> ( false, -1. ); }\n')
rep(kvu, 'predictedState error matrix inversion failed. An invalid vertex will be returned.";\n    return std::pair <bool, double> (false, -1.);\n',
    'predictedState error matrix inversion failed. An invalid vertex will be returned.";\n    svfdebug::updCode() = 12; return std::pair <bool, double> (false, -1.);\n')
rep(kvu, 'S matrix inversion failed. An invalid vertex will be returned.";\n    return std::pair <bool, double> (false, -1.);\n',
    'S matrix inversion failed. An invalid vertex will be returned.";\n    svfdebug::updCode() = 13; return std::pair <bool, double> (false, -1.);\n')
print('patched')
