#include <math.h>

/*
 * Compute the phase velocity along the ray connecting two points in a
 * homogeneous VTI medium by matching the ray angle with a scalar bisection.
 */
float shooting_method(float x0, float y0, float z0, float x1, float y1, float z1, float Vnmoc, float V0c, float eta){
    const float tol_interval = 1.0e-10f;
    const float tol_slope = 1.0e-15f;
    float v_nmo2 = Vnmoc * Vnmoc;
    float v0_2 = V0c * V0c;
    float dx = fabsf(x0 - x1);
    float dy = fabsf(y0 - y1);
    float dz = fabsf(z0 - z1);
    float r = sqrtf(dx * dx + dy * dy);

    if (dz < tol_interval) {
        /* For purely horizontal propagation, the VTI phase velocity is explicit. */
        return sqrtf((1.0f + 2.0f * eta) * v_nmo2);
    }

    float target_slope = r / dz;
    float pa = 0.0f;
    float pb = 1.0f / sqrtf((1.0f + 2.0f * eta) * v_nmo2);
    float pc = 0.5f * (pa + pb);
    float v = 0.0f;
    int iter = 0;

    while (fabsf(pb - pa) >= tol_interval) {
        /*
         * The unknown here is the horizontal slowness component pc. For each
         * trial value, recover pz from the VTI eikonal equation, then compare
         * the resulting ray slope with the geometric source-receiver slope.
         */
        float pz = (1.0f - v_nmo2 * (1.0f + 2.0f * eta) * pc * pc)
            / (v0_2 * (1.0f - 2.0f * eta * v_nmo2 * pc * pc));
        float alpha, beta, vr, vz;

        iter++;
        pz = sqrtf(pz);
        alpha = v_nmo2 * (1.0f + 2.0f * eta) - 2.0f * v0_2 * v_nmo2 * eta * pz * pz;
        beta = v0_2 * (1.0f - 2.0f * v_nmo2 * eta * pc * pc);

        float q = 2.0f * pc * pc * alpha + 2.0f * pz * pz * beta;
        vr = 2.0f * pc * alpha / q;
        vz = 2.0f * pz * beta / q;
        v = sqrtf(vr * vr + vz * vz);

        float slope = vr / vz;
        if (fabsf(slope - target_slope) < tol_slope) {
            return v;
        } else if (slope > target_slope) {
            pb = pc;
        } else {
            pa = pc;
        }
        pc = 0.5f * (pa + pb);
    }

    return v;
}
