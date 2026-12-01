#ifndef RecoVertex_VertexTools_SVFDebug_h
#define RecoVertex_VertexTools_SVFDebug_h
// Debug record of the last SequentialVertexFitter::vertex(tracks) call (instrumentation only; no effect on the fit).
#include <vector>
namespace svfdebug {
  struct Step {
    int updCode;   // KalmanVertexUpdator failure: 0 none; 1 linearized track invalid; 2 predicted-state weight inversion; 3 S inversion (positionUpdate); 11/12/13 the same in chi2Increment
    int status;    // 0 valid; 1 update invalid; 2 position NaN; 3 position outside the bounds
    float x, y, z; // position fitted in this step before any reset (NaN when the update was invalid)
    float shiftT;  // transverse shift between this step's position (after reset) and the previous one: the loop variable
    float shift3;  // the same, 3D
  };
  struct Info {
    int called;
    float linX, linY, linZ;
    int linOutside; // 1 if the linearization point was outside the bounds and reset to (0,0,0)
    int reason;     // 0 valid; 1/2/3 last step invalid by update/NaN/bounds; 4 step limit reached with a valid last step; -1 not reached
    int nSteps;
    int smoothedValid;
    std::vector<Step> steps;
  };
  Info& info();
  int& updCode();
  void begin();
  int& shift3D();  // counterfactual switch: 1 = loop on the 3D shift instead of the transverse one (default 0 = production)
}
#endif
