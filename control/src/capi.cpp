// C interface for the software-in-the-loop bench and the Python tests.
#include "kr12/controller.hpp"
#include <cstring>
using namespace kr12;
extern "C" {
void* kr_new() { return new Controller; } void kr_free(void* c) { delete static_cast<Controller*>(c); }
void kr_step(void* c, const Inputs* i, Outputs* o) { static_cast<Controller*>(c)->step(*i, *o); }
int kr_sizes(int k) { return k == 0 ? sizeof(Inputs) : k == 1 ? sizeof(Outputs) : k == 2 ? sizeof(TxPdo) : sizeof(RxPdo); }
int kr_enable(void* c) { return static_cast<Controller*>(c)->enable(); } void kr_disable(void* c) { static_cast<Controller*>(c)->disable(); } void kr_stop(void* c, int off) { static_cast<Controller*>(c)->stop(off); } void kr_reset(void* c) { static_cast<Controller*>(c)->reset(); }
int kr_ptp(void* c, const double* q, double v, double a) { Joints j; std::memcpy(j.data(), q, 48); return int(static_cast<Controller*>(c)->movePtp(j, v, a)); }
int kr_lin(void* c, const double* p, const double* R, double v, double w, double a) { Pose t; t.p = {p[0], p[1], p[2]}; std::memcpy(t.R.m, R, 72); return int(static_cast<Controller*>(c)->moveLin(t, v, w, a)); }
double kr_clearance(const double* q) { Joints j; std::memcpy(j.data(), q, 48); return clearance(j); }
int kr_mode(void* c) { return int(static_cast<Controller*>(c)->mode()); } int kr_alarm(void* c) { return int(static_cast<Controller*>(c)->alarm()); }
void kr_setpoint(void* c, double* o) { const Setpoint& s = static_cast<Controller*>(c)->setpoint(); std::memcpy(o, s.q.data(), 48); std::memcpy(o + 6, s.qd.data(), 48); std::memcpy(o + 12, s.qdd.data(), 48); std::memcpy(o + 18, s.tau.data(), 48); }
double kr_payest(void* c) { double m; return static_cast<Controller*>(c)->payloadEstimate(m) ? m : -1; } void kr_payskip(void* c) { static_cast<Controller*>(c)->skipPayloadCheck(); }
void kr_payload(void* c, double m) { Payload p; if (m <= 0) p.m = 0; else { for (double& i : p.I) i *= m / p.m; p.m = m; } static_cast<Controller*>(c)->setPayload(p); }
}
