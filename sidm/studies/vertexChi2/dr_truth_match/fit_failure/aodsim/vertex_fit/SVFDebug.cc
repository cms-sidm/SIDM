#include "RecoVertex/VertexTools/interface/SVFDebug.h"
namespace svfdebug {
  static thread_local Info g_info;
  static thread_local int g_upd = 0;
  Info& info() { return g_info; }
  int& updCode() { return g_upd; }
  static thread_local int g_s3 = 0;
  int& shift3D() { return g_s3; }
  void begin() {
    g_info = Info();
    g_info.called = 1; g_info.linX = g_info.linY = g_info.linZ = 0.f; g_info.linOutside = -1;
    g_info.reason = -1; g_info.nSteps = 0; g_info.smoothedValid = -1; g_upd = 0;
  }
}
