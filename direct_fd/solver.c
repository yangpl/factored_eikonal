#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "cstd.h"

#define FAR_TIME 1000.0
#define ROOT_COUNT 2

float h1, h2, h3;
int n1, n2, n3;
float x_source, y_source, z_source;
int iteration;

float shooting_method(float x0, float y0, float z0, float x1, float y1, float z1, float Vnmoc, float V0c, float eta);

static int clamp_index(int idx, int upper_bound) {
    if (idx < 0) {
        return 0;
    }
    if (idx >= upper_bound) {
        return upper_bound - 1;
    }
    return idx;
}

static bool equals(float a, float b){
    return fabsf(a - b) < 1e-12f;
}

/* Precompute the directional velocities used by the local update formulas. */
void get_velocity(float*** Vnmo, float*** V0, float*** eta, float*** v_xy, float*** v_xz, float*** v_yz, float*** v_xyz){
    for(int i=0; i<n1; i++){
        for(int j=0; j<n2; j++){
            for(int k=0; k<n3; k++){
                float Vnmoc = Vnmo[i][j][k], V0c = V0[i][j][k], etac = eta[i][j][k];
                v_xy[i][j][k] = Vnmoc*sqrt(1+2*etac);
                v_xz[i][j][k] = shooting_method(i*h1, j*h2, k*h3, (i+1)*h1, j*h2, (k+1)*h3, Vnmoc, V0c, etac);
                v_yz[i][j][k] = shooting_method(i*h1, j*h2, k*h3, i*h1, (j+1)*h2, (k+1)*h3, Vnmoc, V0c, etac);
                v_xyz[i][j][k] = shooting_method(i*h1, j*h2, k*h3, (i+1)*h1, (j+1)*h2, (k+1)*h3, Vnmoc, V0c, etac);
            }
        }
    }
}
   
void init(float*** T, float*** Vnmo, float*** V0, float*** eta){
    /*
     * Initialize the FSM field with a large value everywhere, then seed the
     * 2 x 2 x 2 block around the source using the homogeneous shooting
     * solution built from the source-cell parameters. This follows the
     * initialization step described in the paper for the direct solver.
     */
    for(int i=0; i<n1; i++)
        for(int j=0; j<n2; j++)
            for(int k=0; k<n3; k++)
                T[i][j][k] = FAR_TIME;

    int xc = clamp_index((int)(x_source/h1), n1);
    int yc = clamp_index((int)(y_source/h2), n2);
    int zc = clamp_index((int)(z_source/h3), n3);
    float Vnmoc = Vnmo[xc][yc][zc], V0c = V0[xc][yc][zc], etac = eta[xc][yc][zc];
    float vel, dx, dy, dz, dist;
    int num = 1;
    for(int i=xc; i<=clamp_index(xc+num, n1); i++){
        for(int j=yc; j<=clamp_index(yc+num, n2); j++){
            for(int k=zc; k<=clamp_index(zc+num, n3); k++){
                dx = x_source - i*h1;
                dy = y_source - j*h2;
                dz = z_source - k*h3;
                vel = shooting_method(x_source, y_source, z_source, i*h1, j*h2, k*h3, Vnmoc, V0c, etac);
                dist = sqrt(dx*dx+dy*dy+dz*dz);
                T[i][j][k] = dist/vel;
            }
        }
    }
}

bool is_causality_3D(int im, int jm, int km, int ia, int ja, int ka, int ib, int jb, int kb, int ic, int jc, int kc,
     float Tm, float*** T, float*** Vnmo, float*** V0, float*** eta){
        /*
         * After solving the local algebraic update, verify that the associated
         * characteristic ray points into the interior of the active tetrahedron.
         * This is the discrete version of the paper's causality test used to
         * reject roots that satisfy the algebra but correspond to the wrong
         * upwind element.
         */
        float Ta = T[ia][ja][ka], Tb = T[ib][jb][kb], Tc = T[ic][jc][kc];
        float Vnmoc = Vnmo[im][jm][km], V0c = V0[im][jm][km], etac = eta[im][jm][km];
        float Vnmoc2 = Vnmoc*Vnmoc, V0c2 = V0c*V0c;
        float dx,dy,dz,px,py,pz,vx,vy,vz;
        if(Tm <= 0) return false;
        if(ia != im){
            dx = (im-ia)*h1;
            px = (Tm-Ta)/dx;
            if(ka != kb){
                dy = (jc-jb)*h2;
                dz = (kb-ka)*h3;
                py = (Tc-Tb)/dy;
                pz = (Tb-Ta)/dz;
                vx = 2*px*(Vnmoc2*(1+2*etac)-2*V0c2*Vnmoc2*etac*pz*pz);
                vy = 2*py*(Vnmoc2*(1+2*etac)-2*V0c2*Vnmoc2*etac*pz*pz);
                vz = 2*V0c2*pz*(1-2*Vnmoc2*etac*(px*px+py*py));
                int flag = (vx*dx > 0) && (vy*dy <= 0) && (vz*dz <= 0);
                float a = h2*fabs(vz) - h3*fabs(vy);
                float b = h3*fabs(vx) - h1*fabs(vz);
                if(flag && a>=0 && b>=0) return true;
                else return false;
            }else if(ka == kb){
                dy = (jb-ja)*h2;
                dz = (kc-kb)*h3;
                py = (Tb-Ta)/dy;
                pz = (Tc-Tb)/dz;
                vx = 2*px*(Vnmoc2*(1+2*etac)-2*V0c2*Vnmoc2*etac*pz*pz);
                vy = 2*py*(Vnmoc2*(1+2*etac)-2*V0c2*Vnmoc2*etac*pz*pz);
                vz = 2*V0c2*pz*(1-2*Vnmoc2*etac*(px*px+py*py));
                int flag = (vx*dx > 0) && (vy*dy <= 0) && (vz*dz <= 0);
                float a = h3*fabs(vy) - h2*fabs(vz);
                float b = h2*fabs(vx) - h1*fabs(vy);
                if(flag && a>=0 && b>=0) return true;
                else return false;
            }
        }else if(ja != jm){
            dy = (jm-ja)*h2;
            py = (Tm-Ta)/dy;
            if(ka != kb){
                dx = (ic-ib)*h1;
                dz = (kb-ka)*h3;
                px = (Tc-Tb)/dx;
                pz = (Tb-Ta)/dz;
                vx = 2*px*(Vnmoc2*(1+2*etac)-2*V0c2*Vnmoc2*etac*pz*pz);
                vy = 2*py*(Vnmoc2*(1+2*etac)-2*V0c2*Vnmoc2*etac*pz*pz);
                vz = 2*V0c2*pz*(1-2*Vnmoc2*etac*(px*px+py*py));
                int flag = (vx*dx <= 0) && (vy*dy > 0) && (vz*dz <= 0);
                float a = h1*fabs(vz) - h3*fabs(vx);
                float b = h3*fabs(vy) - h2*fabs(vz);
                if(flag && a>=0 && b>=0) return true;
                else return false;
            }else if(ka == kb){
                dx = (ib-ia)*h1;
                dz = (kc-kb)*h3;
                px = (Tb-Ta)/dx;
                pz = (Tc-Tb)/dz;
                vx = 2*px*(Vnmoc2*(1+2*etac)-2*V0c2*Vnmoc2*etac*pz*pz);
                vy = 2*py*(Vnmoc2*(1+2*etac)-2*V0c2*Vnmoc2*etac*pz*pz);
                vz = 2*V0c2*pz*(1-2*Vnmoc2*etac*(px*px+py*py));
                int flag = (vx*dx <= 0) && (vy*dy > 0) && (vz*dz <= 0);
                float a = h3*fabs(vx) - h1*fabs(vz);
                float b = h1*fabs(vy) - h2*fabs(vx);
                if(flag && a>=0 && b>=0) return true;
                else return false;
            }
        }else if(ka != km){
            dz = (km-ka)*h3;
            pz = (Tm-Ta)/dz;
            if(ja != jb){
                dx = (ic-ib)*h1;
                dy = (jb-ja)*h2;
                px = (Tc-Tb)/dx;
                py = (Tb-Ta)/dy;
                vx = 2*px*(Vnmoc2*(1+2*etac)-2*V0c2*Vnmoc2*etac*(py*py+pz*pz));
                vy = 2*py*(Vnmoc2*(1+2*etac)-2*V0c2*Vnmoc2*etac*(px*px+pz*pz));
                vz = 2*pz*V0c2*(1-2*Vnmoc2*etac*(px*px+py*py));
                int flag = (vx*dx <= 0) && (vy*dy <= 0) && (vz*dz > 0);
                float a = h1*fabs(vy) - h2*fabs(vx);
                float b = h2*fabs(vz) - h3*fabs(vy);
                if(flag && a>=0 && b>=0) return true;
                else return false;
            }else if(ja == jb){
                dx = (ib-ia)*h1;
                dy = (jc-jb)*h2;
                px = (Tb-Ta)/dx;
                py = (Tc-Tb)/dy;
                vx = 2*px*(Vnmoc2*(1+2*etac)-2*V0c2*Vnmoc2*etac*(py*py+pz*pz));
                vy = 2*py*(Vnmoc2*(1+2*etac)-2*V0c2*Vnmoc2*etac*(px*px+pz*pz));
                vz = 2*pz*V0c2*(1-2*Vnmoc2*etac*(px*px+py*py));
                int flag = (vx*dx <= 0) && (vy*dy <= 0) && (vz*dz > 0);
                float a = h2*fabs(vx) - h1*fabs(vy);
                float b = h1*fabs(vz) - h3*fabs(vx);
                if(flag && a>=0 && b>=0) return true;
                else return false;
            }
        }
        return false;
     }

float tri_solver_2D(int im, int jm, int km, int ia, int ja, int ka, int ib, int jb, int kb,
     float*** T, float*** Vnmo, float*** V0, float*** eta, float*** v_xy, float*** v_xz, float*** v_yz, float*** v_xyz){
        /*
         * Solve the update on one face of the local pyramid. The paper splits
         * these face problems into three groups:
         *   1. non-inclined planes (xy / yz / xz),
         *   2. inclined planes with a horizontal characteristic constraint,
         *   3. inclined planes with mixed horizontal-vertical constraints.
         * This function implements all of those fallback face updates.
         */
        float Ta = T[ia][ja][ka], Tb = T[ib][jb][kb], Tm = T[im][jm][km];
        float Vnmoc = Vnmo[im][jm][km], V0c = V0[im][jm][km], etac = eta[im][jm][km];
        float Vnmoc2 = Vnmoc*Vnmoc, V0c2 = V0c*V0c;
        int ie = 0, je = 0, ke = 0, ig = 0, jg = 0, kg = 0, flag=1;
        float Te, Tg, dx, dy, dz;
        float px = 0.0f, py = 0.0f, pz = 0.0f;
        float vx = 0.0f, vy = 0.0f, vz = 0.0f;
        float result=FAR_TIME;
        float* root = alloc1float(ROOT_COUNT);
        if(Ta == FAR_TIME && Tb == FAR_TIME) return fmin(Tm, FAR_TIME);
        if(km == ka && km == kb){ // xy plane
            if(im != ia && jm != ja){
                ie = ia; je = ja; ke = ka;
                ig = ib; jg = jb; kg = kb;
            }else{
                ie = ib; je = jb; ke = kb;
                ig = ia; jg = ja; kg = ka;
            }
            Te = T[ie][je][ke]; Tg = T[ig][jg][kg];
            if(Tg == FAR_TIME) return fmin(Tm, Te + sqrt(h1*h1+h2*h2)/v_xy[im][jm][km]);
            if(im == ig){
                if(Te == FAR_TIME) return fmin(Tm, Tg + h2/(Vnmoc*sqrt(1+2*etac)));
                dy = (jm-jg)*h2; dx = (ie-ig)*h1;
                px = (Te-Tg)/dx;
                float alpha = 1./(Vnmoc2*(1+2*etac)) - px*px;
                if(alpha>=0){
                    py = sqrt(alpha);
                    root[0] = Tg + py*dy; root[1] = Tg - py*dy;
                    for(int i=0; i<ROOT_COUNT; i++){
                        if(Tg > Te && root[i] > Tg && fabs(py)/h2 > fabs(px)/h1){
                            flag = 0;
                            result = fmin(root[i], result);
                        }
                    }
                }
                if(flag){
                    float t1 = Te + sqrt(h1*h1+h2*h2)/v_xy[im][jm][km];
                    float t2 = Tg + h2/(Vnmoc*sqrt(1+2*etac));
                    result = fmin(result, fmin(t1, t2));
                }
            }else if(jm == jg){
                if(Te == FAR_TIME) return fmin(Tm, Tg + h1/(Vnmoc*sqrt(1+2*etac)));
                dx = (im-ig)*h1; dy = (je-jg)*h2;
                py = (Te-Tg)/dy;
                float alpha = 1./(Vnmoc2*(1+2*etac)) - py*py;
                if(alpha>=0){
                    px = sqrt(alpha);
                    root[0] = Tg + px*dx; root[1] = Tg - px*dx;
                    for(int i=0; i<ROOT_COUNT; i++){
                        if(Tg > Te && root[i] > Tg && fabs(py)/h2 < fabs(px)/h1){
                            flag = 0;
                            result = fmin(root[i], result);
                        }
                    }
                }
                if(flag){
                    float t1 = Te + sqrt(h1*h1+h2*h2)/v_xy[im][jm][km];
                    float t2 = Tg + h1/(Vnmoc*sqrt(1+2*etac));
                    result = fmin(result, fmin(t1, t2));
                }
            }
        }else if(im == ia && im == ib){ // yz plane
            if(jm != ja && km != ka){
                ie = ia; je = ja; ke = ka;
                ig = ib; jg = jb; kg = kb;
            }else{
                ie = ib; je = jb; ke = kb;
                ig = ia; jg = ja; kg = ka;
            }
            Te = T[ie][je][ke]; Tg = T[ig][jg][kg];
            if(Tg == FAR_TIME) return fmin(Tm, Te + sqrt(h2*h2+h3*h3)/v_yz[im][jm][km]);
            if(jm == jg){
                if(Te == FAR_TIME) return fmin(Tm, Tg + h3/V0c);
                dz = (km-kg)*h3; dy = (je-jg)*h2;
                py = (Te-Tg)/dy;
                float alpha = 1-Vnmoc2*(1+2*etac)*py*py;
                float beta = V0c2*(1-2*etac*Vnmoc2*py*py);
                if(alpha>=0){
                    pz = sqrt(alpha/beta);
                    root[0] = Tg + pz*dz; root[1] = Tg - pz*dz;
                    for(int i=0; i<ROOT_COUNT; i++){
                        vy = 2*py*(Vnmoc2*(1+2*etac)-2*V0c2*Vnmoc2*etac*pz*pz);
                        vz = 2*V0c2*pz*(1-2*Vnmoc2*etac*py*py);
                        if(Tg > Te && root[i] > Tg && fabs(vz)/h3 - fabs(vy)/h2 > 0){
                            flag = 0;
                            result = fmin(root[i], result);
                        }
                    }
                }
                if(flag){
                    float t1 = Te + sqrt(h2*h2+h3*h3)/v_yz[im][jm][km];
                    float t2 = Tg + h3/V0c;
                    result = fmin(result, fmin(t1, t2));
                }
            }else if(km == kg){
                if(Te == FAR_TIME) return fmin(Tm, Tg + h2/(Vnmoc*sqrt(1+2*etac)));
                dy = (jm-jg)*h2; dz = (ke-kg)*h3;
                pz = (Te-Tg)/dz;
                float alpha = 1. - V0c2*pz*pz;
                float beta = Vnmoc2*((1+2*etac)-2*etac*V0c2*pz*pz);
                if(alpha>=0){
                    py = sqrt(alpha/beta);
                    root[0] = Tg + py*dy; root[1] = Tg - py*dy;
                    for(int i=0; i<ROOT_COUNT; i++){
                        vy = 2*py*(Vnmoc2*(1+2*etac)-2*V0c2*Vnmoc2*etac*pz*pz);
                        vz = 2*V0c2*pz*(1-2*Vnmoc2*etac*py*py);
                        if(Tg > Te && root[i] > Tg && fabs(vz)/h3 - fabs(vy)/h2 < 0){
                            flag = 0;
                            result = fmin(root[i], result);
                        }
                    }
                }
                if(flag){
                    float t1 = Te + sqrt(h2*h2+h3*h3)/v_yz[im][jm][km];
                    float t2 = Tg + h2/(Vnmoc*sqrt(1+2*etac));
                    result = fmin(result, fmin(t1, t2));
                }
            }
        }else if(jm == ja && jm == jb){ // xz plane
            if(im != ia && km != ka){
                ie = ia; je = ja; ke = ka;
                ig = ib; jg = jb; kg = kb;
            }else{
                ie = ib; je = jb; ke = kb;
                ig = ia; jg = ja; kg = ka;
            }
            Te = T[ie][je][ke]; Tg = T[ig][jg][kg];
            if(Tg == FAR_TIME) return fmin(Tm, Te + sqrt(h1*h1+h3*h3)/v_xz[im][jm][km]);
            if(im == ig){
                if(Te == FAR_TIME) return fmin(Tm, Tg + h3/V0c);
                dz = (km-kg)*h3; dx = (ie-ig)*h1;
                px = (Te-Tg)/dx;
                float alpha = 1 - Vnmoc2*(1+2*etac)*px*px;
                float beta = V0c2*(1-2*etac*Vnmoc2*px*px);
                if(alpha>=0){
                    pz = sqrt(alpha/beta);
                    root[0] = Tg + pz*dz; root[1] = Tg - pz*dz;
                    for(int i=0; i<ROOT_COUNT; i++){
                        vx = 2*px*(Vnmoc2*(1+2*etac)-2*V0c2*Vnmoc2*etac*pz*pz);
                        vz = 2*V0c2*pz*(1-2*Vnmoc2*etac*px*px);
                        if(Tg > Te && root[i] > Tg && fabs(vz)/h3 - fabs(vx)/h1 > 0){
                            flag = 0;
                            result = fmin(root[i], result);
                        }
                    }
                }
                if(flag){
                    float t1 = Te + sqrt(h1*h1+h3*h3)/v_xz[im][jm][km];
                    float t2 = Tg + h3/V0c;
                    result = fmin(result, fmin(t1, t2));
                }
            }else if(km == kg){
                if(Te == FAR_TIME) return fmin(Tm, Tg + h1/(Vnmoc*sqrt(1+2*etac)));
                dx = (im-ig)*h1; dz = (ke-kg)*h3;
                pz = (Te-Tg)/dz;
                float alpha = 1 - V0c2*pz*pz;
                float beta = Vnmoc2*((1+2*etac)-2*etac*V0c2*pz*pz);
                if(alpha>=0){
                    px = sqrt(alpha/beta);
                    root[0] = Tg + px*dx; root[1] = Tg - px*dx;
                    for(int i=0; i<ROOT_COUNT; i++){
                        vx = 2*px*(Vnmoc2*(1+2*etac)-2*V0c2*Vnmoc2*etac*pz*pz);
                        vz = 2*V0c2*pz*(1-2*Vnmoc2*etac*px*px);
                        if(Tg > Te && root[i] > Tg && fabs(vz)/h3 - fabs(vx)/h1 < 0){
                            flag = 0;
                            result = fmin(root[i], result);
                        }
                    }
                }
                if(flag){
                    float t1 = Te + sqrt(h1*h1+h3*h3)/v_xz[im][jm][km];
                    float t2 = Tg + h1/(Vnmoc*sqrt(1+2*etac));
                    result = fmin(result, fmin(t1, t2));
                }
            }
        }else{   // tilting plane
            /*
             * Inclined faces correspond to the special cases derived in the
             * paper. Cases 1-2 admit direct formulas after enforcing the
             * characteristic constraint; cases 3-6 use scalar bisection to
             * satisfy the mixed constraint and then apply the same causality
             * acceptance rule as the full tetrahedral solve.
             */
            if(im != ia && jm != ja && km != ka){
                ie = ia; je = ja; ke = ka;
                ig = ib; jg = jb; kg = kb;
            }else if(im != ib && jm != jb && km != kb){
                ie = ib; je = jb; ke = kb;
                ig = ia; jg = ja; kg = ka;
            }
            Te = T[ie][je][ke]; Tg = T[ig][jg][kg];
            if(Tg == FAR_TIME) return fmin(Tm, Te + sqrt(h1*h1+h2*h2+h3*h3)/v_xyz[im][jm][km]);
            int niter = 25;
            if(im == ig && jm == jg && km != kg){  // case 1
                if(Te == FAR_TIME) return fmin(Tm, Tg + h3/V0c);
                dz = (km-kg)*h3; dx = (ie-ig)*h1; dy = (je-jg)*h2;
                float temp = Te - Tg;
                if(temp <= 0){
                    px = (temp*dx)/(dx*dx+dy*dy);
                    py = (temp*dy)/(dx*dx+dy*dy);
                    float alpha = 1 - Vnmoc2*(1+2*etac)*(px*px+py*py);
                    float beta = V0c2*(1-2*etac*Vnmoc2*(px*px+py*py));
                    if(alpha>=0){
                        pz = sqrt(alpha/beta);
                        if(dz < 0) pz = -pz;
                        float r = Tg + pz*dz;
                        vx = 2*px*(Vnmoc2*(1+2*etac)-2*V0c2*Vnmoc2*etac*pz*pz);
                        vy = 2*py*(Vnmoc2*(1+2*etac)-2*V0c2*Vnmoc2*etac*pz*pz);
                        vz = 2*V0c2*pz*(1-2*Vnmoc2*etac*(px*px+py*py));
                        float vr = sqrt(vx*vx+vy*vy);
                        if(fabs(vz)/h3 - vr/sqrt(h1*h1+h2*h2) >= 0){
                            flag = 0;
                            result = fmin(r, result);
                        }
                    }
                }
                if(flag){
                    float t1 = Te + sqrt(h1*h1+h2*h2+h3*h3)/v_xyz[im][jm][km];
                    float t2 = Tg + h3/V0c;
                    result = fmin(result, fmin(t1, t2));
                }
            }else if(im != ig && jm != jg && km == kg){  // case 2
                if(Te == FAR_TIME) return fmin(Tm, Tg + sqrt(h1*h1+h2*h2)/(Vnmoc*sqrt(1+2*etac)));
                dy = (jm-jg)*h2; dx = (im-ig)*h1; dz = (ke-kg)*h3;
                float temp = Te - Tg;
                if(temp <= 0){
                    pz = temp/dz;
                    float alpha = 1 - V0c2*pz*pz;
                    float beta = Vnmoc2*((1+2*etac)-2*etac*V0c2*pz*pz);
                    if(alpha>=0){
                        px = sqrt((alpha/beta)*(dx*dx/(dx*dx+dy*dy)));
                        py = sqrt((alpha/beta)*(dy*dy/(dx*dx+dy*dy)));
                        if(dx < 0) px = -px;
                        if(dy < 0) py = -py;
                        float r = Tg + px*dx + py*dy;
                        vx = 2*px*(Vnmoc2*(1+2*etac)-2*V0c2*Vnmoc2*etac*pz*pz);
                        vy = 2*py*(Vnmoc2*(1+2*etac)-2*V0c2*Vnmoc2*etac*pz*pz);
                        vz = 2*V0c2*pz*(1-2*Vnmoc2*etac*(px*px+py*py));
                        float vr = sqrt(vx*vx+vy*vy);
                        if(fabs(vz)/h3 - vr/sqrt(h1*h1+h2*h2) <= 0){
                            flag = 0;
                            result = fmin(r, result);
                        }
                    }
                }
                if(flag){
                    float t1 = Te + sqrt(h1*h1+h2*h2+h3*h3)/v_xyz[im][jm][km];
                    float t2 = Tg + sqrt(h1*h1+h2*h2)/ (Vnmoc*sqrt(1+2*etac));
                    result = fmin(result, fmin(t1, t2));
                }
            }else if(im == ig && jm != jg && km == kg){  // case 3
                if(Te == FAR_TIME) return fmin(Tm, Tg + h2/(Vnmoc*sqrt(1+2*etac)));
                dy = (jm-jg)*h2; dz = (ke-kg)*h3; dx = (ie-ig)*h1; 
                float LEFT = 0, RIGHT = 1/V0c, MID = (LEFT + RIGHT)/2;
                // define val_func(pz) = Te - Tg - px*dx - pz*dz;  
                // enforce Te - Tg < 0,  px*dx < 0, pz*dz < 0;
                if(Te - Tg < 0){   // for the causality
                    // val_func(pz = LEFT) = Te - Tg < 0;
                    // calculate val_func(pz = RIGHT)
                    float val = Te - Tg + fabs(dz/V0c) + fabs(dx*dx*V0c/(Vnmoc2*dz));
                    if(val > 0){ // val_func(RIGHT) > 0
                        // calculate pz && px by dichotomy
                        int iter = 0;
                        float alpha, beta, temp = 0.0f;
                        while(RIGHT >= LEFT){
                            pz = dz>0? -MID : MID;
                            alpha = 1 - V0c2*pz*pz;
                            beta = Vnmoc2*((1+2*etac)-2*etac*V0c2*pz*pz);
                            temp = alpha/beta; // px*px + py*py
                            vz = 2*V0c2*pz*(1-2*Vnmoc2*etac*temp);
                            vx = vz*dx/dz;
                            px = vx/(2*(Vnmoc2*(1+2*etac)-2*V0c2*Vnmoc2*etac*pz*pz));
                            val = Te - Tg - px*dx - pz*dz;
                            if(equals(val, 0)) break;
                            else if(val > 0){
                                RIGHT = MID; MID = (LEFT + RIGHT)/2;
                            }else{
                                LEFT = MID; MID = (LEFT + RIGHT)/2;
                            }
                            if(iter++ > niter) break;
                        }
                        if(temp - px*px >= 0){
                            py = sqrt(temp - px*px);
                            if(dy < 0) py = -py;  // for the causality
                            vy = 2*py*(Vnmoc2*(1+2*etac)-2*V0c2*Vnmoc2*etac*pz*pz);
                            if(fabs(vy/h2) - fabs(vz/h3) > 0){  // causality condition
                                float r = Tg + py*dy;
                                flag = 0;
                                result = fmin(r, result);
                            }
                        }
                    }
                }
                if(flag){
                    float t1 = Te + sqrt(h1*h1+h2*h2+h3*h3)/v_xyz[im][jm][km];
                    float t2 = Tg + h2/(Vnmoc*sqrt(1+2*etac));
                    result = fmin(result, fmin(t1, t2));
                }            
            }else if(im != ig && jm == jg && km != kg){   // case 4
                if(Te == FAR_TIME) return fmin(Tm, Tg + sqrt(h1*h1+h3*h3)/v_xz[im][jm][km]);
                dx = (im-ig)*h1; dz = (km-kg)*h3; dy = (je-jg)*h2; 
                py = (Te - Tg)/dy;
                float alpha, beta;
                if(1./(Vnmoc2*(1+2*etac)) - py*py > 0){
                    float LEFT = 0, RIGHT = sqrt(1./(Vnmoc2*(1+2*etac)) - py*py), MID = (LEFT + RIGHT)/2;
                    // val_func(px) = -dz*vx + dx*vz;
                    float val_right, val;
                    if(dx*dz > 0){
                        val_right = -1;
                    }else{
                        val_right = 1;
                    }
                    if(py*dy < 0){ // for the causality
                        // calculate px && pz by dichotomy
                        int iter = 0;
                        while(RIGHT >= LEFT){
                            px = dx>0? MID : -MID;
                            alpha = 1 - Vnmoc2*(1+2*etac)*(px*px+py*py);
                            beta = V0c2*(1-2*etac*Vnmoc2*(px*px+py*py));
                            pz = sqrt(alpha/beta);
                            if(dz < 0) pz = -pz; // for the causality
                            vz = 2*V0c2*pz*(1-2*Vnmoc2*etac*(px*px+py*py));
                            vx = 2*px*(Vnmoc2*(1+2*etac)-2*V0c2*Vnmoc2*etac*pz*pz);
                            val = -dz*vx + dx*vz;
                            if(equals(val, 0)) break;
                            else if(val*val_right < 0){
                                LEFT = MID; MID = (LEFT + RIGHT)/2;
                            }else{
                                RIGHT = MID; MID = (LEFT + RIGHT)/2;
                                val_right = val;
                            }
                            if(iter++ > niter) break;
                        }
                        vy = 2*py*(Vnmoc2*(1+2*etac)-2*V0c2*Vnmoc2*etac*pz*pz);
                        if(fabs(vy/h2) - fabs(vz/h3) < 0){  // causality condition
                            float r = Tg + px*dx + pz*dz;
                            flag = 0;
                            result = fmin(r, result);
                        }
                    }
                } 
                if(flag){
                    float t1 = Te + sqrt(h1*h1+h2*h2+h3*h3)/v_xyz[im][jm][km];
                    float t2 = Tg + sqrt(h1*h1+h3*h3)/v_xz[im][jm][km];
                    result = fmin(result, fmin(t1, t2));
                }              
            }else if(im != ig && jm == jg && km == kg){   // case 5
                if(Te == FAR_TIME) return fmin(Tm, Tg + h1/(Vnmoc*sqrt(1+2*etac)));
                dx = (im-ig)*h1; dy = (je-jg)*h2; dz = (ke-kg)*h3;
                float LEFT = 0, RIGHT = 1/V0c, MID = (LEFT + RIGHT)/2;
                // define val_func(pz) = Te - Tg - py*dy - pz*dz;  
                // enforce Te - Tg < 0,  py*dy < 0, pz*dz < 0;
                if(Te - Tg < 0){   // for the causality
                    // val_func(pz = LEFT) = Te - Tg < 0;
                    // calculate val_func(pz = RIGHT)
                    float val = Te - Tg + fabs(dz/V0c) + fabs(dy*dy*V0c/(Vnmoc2*dz));
                    if(val > 0){ // val_func(RIGHT) > 0
                        // calculate pz && py by dichotomy
                        int iter = 0;
                        float alpha, beta, temp = 0.0f;
                        while(RIGHT >= LEFT){
                            pz = dz>0? -MID : MID;
                            alpha = 1 - V0c2*pz*pz;
                            beta = Vnmoc2*((1+2*etac)-2*etac*V0c2*pz*pz);
                            temp = alpha/beta; // px*px + py*py
                            vz = 2*V0c2*pz*(1-2*Vnmoc2*etac*temp);
                            vy = dy*vz/dz;
                            py = vy/(2*(Vnmoc2*(1+2*etac)-2*V0c2*Vnmoc2*etac*pz*pz));
                            val = Te - Tg - py*dy - pz*dz;
                            if(equals(val, 0)) break;
                            else if(val > 0){
                                RIGHT = MID; MID = (LEFT + RIGHT)/2;
                            }else{
                                LEFT = MID; MID = (LEFT + RIGHT)/2;
                            }
                            if(iter++ > niter) break;
                        }
                        if(temp - py*py >= 0){
                            px = sqrt(temp - py*py);
                            if(dx < 0) px = -px;  // for the causality
                            vx = 2*px*(Vnmoc2*(1+2*etac)-2*V0c2*Vnmoc2*etac*pz*pz);
                            if(fabs(vx/h1) - fabs(vz/h3) > 0){  // causality condition
                                float r = Tg + px*dx;
                                flag = 0;
                                result = fmin(r, result);
                            }
                        }
                    }
                }
                if(flag){
                    float t1 = Te + sqrt(h1*h1+h2*h2+h3*h3)/v_xyz[im][jm][km];
                    float t2 = Tg + h1/(Vnmoc*sqrt(1+2*etac));
                    result = fmin(result, fmin(t1, t2));
                }          
            }else if(im == ig && jm != jg && km != kg){   // case 6
                if(Te == FAR_TIME) return fmin(Tm, Tg + sqrt(h2*h2+h3*h3)/v_yz[im][jm][km]);
                dy = (jm-jg)*h2; dx = (ie-ig)*h1; dz = (km-kg)*h3;
                px = (Te - Tg)/dx;
                float alpha, beta;
                if(1./(Vnmoc2*(1+2*etac)) - px*px > 0){
                    float LEFT = 0, RIGHT = sqrt(1./(Vnmoc2*(1+2*etac)) - px*px), MID = (LEFT + RIGHT)/2;
                    // val_func(py) = -dz*vy + dy*vz;
                    float val_right, val;
                    if(dy*dz > 0){
                        val_right = -1;
                    }else{
                        val_right = 1;
                    }
                    if(px*dx < 0){ // for the causality
                        // calculate py && pz by dichotomy
                        int iter = 0;
                        while(RIGHT >= LEFT){
                            py = dy>0? MID : -MID;
                            alpha = 1 - Vnmoc2*(1+2*etac)*(px*px+py*py);
                            beta = V0c2*(1-2*etac*Vnmoc2*(px*px+py*py));
                            pz = sqrt(alpha/beta);
                            if(dz < 0) pz = -pz; // for the causality
                            vz = 2*V0c2*pz*(1-2*Vnmoc2*etac*(px*px+py*py));
                            vy = 2*py*(Vnmoc2*(1+2*etac)-2*V0c2*Vnmoc2*etac*pz*pz);
                            val = -dz*vy + dy*vz;
                            if(equals(val, 0)) break;
                            else if(val*val_right < 0){
                                LEFT = MID; MID = (LEFT + RIGHT)/2;
                            }else{
                                RIGHT = MID; MID = (LEFT + RIGHT)/2;
                                val_right = val;
                            }
                            if(iter++ > niter) break;
                        }
                        vx = 2*px*(Vnmoc2*(1+2*etac)-2*V0c2*Vnmoc2*etac*pz*pz);
                        if(fabs(vx/h1) - fabs(vz/h3) < 0){  // causality condition
                            float r = Tg + py*dy + pz*dz;
                            flag = 0;
                            result = fmin(r, result);
                        }
                    }
                } 
                if(flag){
                    float t1 = Te + sqrt(h1*h1+h2*h2+h3*h3)/v_xyz[im][jm][km];
                    float t2 = Tg + sqrt(h2*h2+h3*h3)/v_yz[im][jm][km];
                    result = fmin(result, fmin(t1, t2));
                }
            }
        }
        free1float(root);
        return fmin(result, Tm);
     }
    
float tri_solver_3D(int im, int jm, int km, int ia, int ja, int ka, int ib, int jb, int kb, int ic, int jc, int kc,
     float*** T, float*** Vnmo, float*** V0, float*** eta, float*** v_xy, float*** v_xz, float*** v_yz, float*** v_xyz){
    /*
     * Solve one tetrahedral local problem inside the current octant. If the
     * 3-D candidate fails the causality test, fall back to the three faces
     * attached to point M and keep the smallest admissible update, exactly as
     * described in the paper for the six-tetrahedron stencil.
     */
    float Ta = T[ia][ja][ka], Tb = T[ib][jb][kb], Tc = T[ic][jc][kc], Tm = T[im][jm][km];
    float Vnmoc = Vnmo[im][jm][km], V0c = V0[im][jm][km], etac = eta[im][jm][km];
    float Vnmoc2 = Vnmoc*Vnmoc, V0c2 = V0c*V0c;
    if(Ta == FAR_TIME && Tb == FAR_TIME && Tc == FAR_TIME) return fmin(Tm, FAR_TIME);
    if(Ta == FAR_TIME){
        float temp = tri_solver_2D(im, jm, km, ib, jb, kb, ic, jc, kc, T, Vnmo, V0, eta, v_xy, v_xz, v_yz, v_xyz);
        return fmin(temp, Tm);
    }
    else if(Tb == FAR_TIME){
        float temp = tri_solver_2D(im, jm, km, ia, ja, ka, ic, jc, kc, T, Vnmo, V0, eta, v_xy, v_xz, v_yz, v_xyz);
        return fmin(temp, Tm);
    }
    else if(Tc == FAR_TIME){
        float temp = tri_solver_2D(im, jm, km, ia, ja, ka, ib, jb, kb, T, Vnmo, V0, eta, v_xy, v_xz, v_yz, v_xyz);
        return fmin(temp, Tm);
    }

    float* root = alloc1float(ROOT_COUNT);
    float px, py, pz;
    float dx, dy, dz;
    float result = FAR_TIME;
    int flag = 1;

    if(ia != im){             // case 1,2
        dx = (im-ia)*h1;
        if(ka != kb){         // case 1
            dy = (jc-jb)*h2;
            dz = (kb-ka)*h3;
            py = (Tc-Tb)/dy;
            pz = (Tb-Ta)/dz;
        }else if(ka == kb){   // case 2
            dy = (jb-ja)*h2;
            dz = (kc-kb)*h3;
            py = (Tb-Ta)/dy;
            pz = (Tc-Tb)/dz;
        }
        float alpha = 1 - V0c2*pz*pz, beta = Vnmoc2*((1+2*etac)-2*etac*V0c2*pz*pz);
        if(alpha>=0){
            float temp = alpha/beta - py*py;
            if(temp>=0){
                px = sqrt(temp);
                root[0] = Ta + px*dx; root[1] = Ta - px*dx;
                for(int i=0; i<ROOT_COUNT; i++){
                    if(is_causality_3D(im, jm, km, ia, ja, ka, ib, jb, kb, ic, jc, kc, root[i], T, Vnmo, V0, eta)){
                        result = fmin(root[i], result);
                        flag = 0;
                    }
                }
            }
        }   
    }else if(ja != jm){       // case 3,4
        dy = (jm-ja)*h2;
        if(ka != kb){         // case 3
            dx = (ic-ib)*h1;
            dz = (kb-ka)*h3;
            px = (Tc-Tb)/dx;
            pz = (Tb-Ta)/dz;
        }else if(ka == kb){   // case 4
            dx = (ib-ia)*h1;
            dz = (kc-kb)*h3;
            px = (Tb-Ta)/dx;
            pz = (Tc-Tb)/dz;
        }
        float alpha = 1 - V0c2*pz*pz, beta = Vnmoc2*((1+2*etac)-2*etac*V0c2*pz*pz);
        if(alpha>=0){
            float temp = alpha/beta - px*px;
            if(temp>=0){
                py = sqrt(temp);
                root[0] = Ta + py*dy; root[1] = Ta - py*dy;
                for(int i=0; i<ROOT_COUNT; i++){
                    if(is_causality_3D(im, jm, km, ia, ja, ka, ib, jb, kb, ic, jc, kc, root[i], T, Vnmo, V0, eta)){
                        result = fmin(root[i], result);
                        flag = 0;
                    }
                }
            }
        }
    }else if(ka != km){ // case 5,6
        dz = (km-ka)*h3;
        if(ja != jb){         // case 5
            dx = (ic-ib)*h1;
            dy = (jb-ja)*h2;
            px = (Tc-Tb)/dx;
            py = (Tb-Ta)/dy;
        }else if(ja == jb){   // case 6
            dx = (ib-ia)*h1;
            dy = (jc-jb)*h2;
            px = (Tb-Ta)/dx;
            py = (Tc-Tb)/dy;
        }
        float alpha = 1 - Vnmoc2*(1+2*etac)*(px*px+py*py), beta = V0c2*(1-2*etac*Vnmoc2*(px*px+py*py));
        if(alpha>=0){
            pz = sqrt(alpha/beta);
            root[0] = Ta + pz*dz; root[1] = Ta - pz*dz;
            for(int i=0; i<ROOT_COUNT; i++){
                if(is_causality_3D(im, jm, km, ia, ja, ka, ib, jb, kb, ic, jc, kc, root[i], T, Vnmo, V0, eta)){
                    result = fmin(root[i], result);
                    flag = 0;
                }
            }
        }
    }
    if(flag){
        float t1 = tri_solver_2D(im, jm, km, ia, ja, ka, ib, jb, kb, T, Vnmo, V0, eta, v_xy, v_xz, v_yz, v_xyz);
        float t2 = tri_solver_2D(im, jm, km, ib, jb, kb, ic, jc, kc, T, Vnmo, V0, eta, v_xy, v_xz, v_yz, v_xyz);
        float t3 = tri_solver_2D(im, jm, km, ia, ja, ka, ic, jc, kc, T, Vnmo, V0, eta, v_xy, v_xz, v_yz, v_xyz);
        result = fmin(result, fmin(t1, fmin(t2, t3)));
    }
    free1float(root);   
    return fmin(result, Tm);
}

void neighbors(int** arr){
    /*  arr[][0,1,2] -> ia,ja,ka;
        arr[][3,4,5] -> ib,jb,kb;
        arr[][6,7,8] -> ic,jc,kc; */
    /*
     * Encode the six tetrahedra of the reference octant. For the other seven
     * octants we reuse the same pattern after flipping signs with the upwind
     * direction selected in find_upwind_stencil().
     */
    arr[0][0] = 1; arr[0][1] = 0; arr[0][2] = 0;
    arr[0][3] = 1; arr[0][4] = 0; arr[0][5] = 1;
    arr[0][6] = 1; arr[0][7] = 1; arr[0][8] = 1;

    arr[1][0] = 1; arr[1][1] = 0; arr[1][2] = 0;
    arr[1][3] = 1; arr[1][4] = 1; arr[1][5] = 0;
    arr[1][6] = 1; arr[1][7] = 1; arr[1][8] = 1;

    arr[2][0] = 0; arr[2][1] = 1; arr[2][2] = 0;
    arr[2][3] = 0; arr[2][4] = 1; arr[2][5] = 1;
    arr[2][6] = 1; arr[2][7] = 1; arr[2][8] = 1;

    arr[3][0] = 0; arr[3][1] = 1; arr[3][2] = 0;
    arr[3][3] = 1; arr[3][4] = 1; arr[3][5] = 0;
    arr[3][6] = 1; arr[3][7] = 1; arr[3][8] = 1;

    arr[4][0] = 0; arr[4][1] = 0; arr[4][2] = 1;
    arr[4][3] = 0; arr[4][4] = 1; arr[4][5] = 1;
    arr[4][6] = 1; arr[4][7] = 1; arr[4][8] = 1;

    arr[5][0] = 0; arr[5][1] = 0; arr[5][2] = 1;
    arr[5][3] = 1; arr[5][4] = 0; arr[5][5] = 1;
    arr[5][6] = 1; arr[5][7] = 1; arr[5][8] = 1;
}

void find_upwind_stencil(float*** T, int xc, int yc, int zc, int* sx, int* sy, int* sz){
    /*
     * Pick the octant whose immediate neighbors currently have the smallest
     * traveltimes. This is the FSM upwind selection step before applying the
     * fixed six-tetrahedron stencil inside that octant.
     */
    if(xc == 0) *sx = 1;
    else if(xc == n1-1) *sx = -1;
    else{
        if(T[xc-1][yc][zc] < T[xc+1][yc][zc]) *sx = -1;
                else *sx = 1;
    }

    if(yc == 0) *sy = 1;
    else if(yc == n2-1) *sy = -1;
    else{
            if(T[xc][yc-1][zc] < T[xc][yc+1][zc]) *sy = -1;
            else *sy = 1;
    }

    if(zc == 0) *sz = 1;
    else if(zc == n3-1) *sz = -1;
    else{
        if(T[xc][yc][zc-1] < T[xc][yc][zc+1]) *sz = -1;
            else *sz = 1;
    }
}

/* Update one grid node using the current upwind stencil. */
void local_solver(int im, int jm, int km, float*** T, float*** Vnmo, float*** V0, float*** eta, 
    float*** v_xy, float*** v_xz, float*** v_yz, float*** v_xyz, int** arr){    
    int xs = clamp_index((int)(x_source/h1), n1);
    int ys = clamp_index((int)(y_source/h2), n2);
    int zs = clamp_index((int)(z_source/h3), n3);
    if((im == xs || im == xs+1) && (jm == ys || jm == ys+1) && (km == zs || km == zs+1)) return;
    int sx,sy,sz,ia,ja,ka,ib,jb,kb,ic,jc,kc;
    float result = FAR_TIME;
    find_upwind_stencil(T, im, jm, km, &sx, &sy, &sz);
    for(int n=0; n<6; n++){
        /* Test all six tetrahedra in the selected octant and keep the best valid update. */
        ia = im + sx*arr[n][0]; ja = jm + sy*arr[n][1]; ka = km + sz*arr[n][2];
        ib = im + sx*arr[n][3]; jb = jm + sy*arr[n][4]; kb = km + sz*arr[n][5];
        ic = im + sx*arr[n][6]; jc = jm + sy*arr[n][7]; kc = km + sz*arr[n][8];
        float temp = tri_solver_3D(im, jm, km, ia, ja, ka, ib, jb, kb, ic, jc, kc,
                        T, Vnmo, V0, eta, v_xy, v_xz, v_yz, v_xyz);
            result = fmin(result, temp);
    }
    T[im][jm][km] = fmin(T[im][jm][km], result);
}

/* Perform the eight directional sweeps used by the fast sweeping method. */
void run_fast_sweep(float*** T, float*** Vnmo, float*** V0, float*** eta, 
    float*** v_xy, float*** v_xz, float*** v_yz, float*** v_xyz, int** arr){    
        /*
         * The paper's alternating-sweep step requires traversing the grid in
         * all sign combinations of (x, y, z). The eight loop nests below are
         * the explicit Gauss-Seidel sweep orderings for those octants.
         */
        printf("direct fd : the 1st sweep\n");
        for(int i=0; i<n1; i++){
            for(int j=0; j<n2; j++){
                for(int k=0; k<n3; k++){
                    local_solver(i, j, k, T, Vnmo, V0, eta, v_xy, v_xz, v_yz, v_xyz, arr);
                }
            }
        }
        
        printf("direct fd : the 2nd sweep\n");
        for(int i=n1-1; i>=0; i--){
            for(int j=0; j<n2; j++){
                for(int k=0; k<n3; k++){
                    local_solver(i, j, k, T, Vnmo, V0, eta, v_xy, v_xz, v_yz, v_xyz, arr);
                }
            }
        }

        printf("direct fd : the 3rd sweep\n");
        for(int i=0; i<n1; i++){
            for(int j=n2-1; j>=0; j--){
                for(int k=0; k<n3; k++){
                    local_solver(i, j, k, T, Vnmo, V0, eta, v_xy, v_xz, v_yz, v_xyz, arr);
                }
            }
        }
        printf("direct fd : the 4th sweep\n");
        for(int i=n1-1; i>=0; i--){
            for(int j=n2-1; j>=0; j--){
                for(int k=0; k<n3; k++){
                    local_solver(i, j, k, T, Vnmo, V0, eta, v_xy, v_xz, v_yz, v_xyz, arr);
                }
            }
        }

        printf("direct fd : the 5th sweep\n");
        for(int i=0; i<n1; i++){
            for(int j=0; j<n2; j++){
                for(int k=n3-1; k>=0; k--){
                    local_solver(i, j, k, T, Vnmo, V0, eta, v_xy, v_xz, v_yz, v_xyz, arr);
                }
            }
        }

        printf("direct fd : the 6th sweep\n");
        for(int i=n1-1; i>=0; i--){
            for(int j=0; j<n2; j++){
                for(int k=n3-1; k>=0; k--){
                    local_solver(i, j, k, T, Vnmo, V0, eta, v_xy, v_xz, v_yz, v_xyz, arr);
                }
            }
        }

        printf("direct fd : the 7th sweep\n");
        for(int i=0; i<n1; i++){
            for(int j=n2-1; j>=0; j--){
                for(int k=n3-1; k>=0; k--){
                    local_solver(i, j, k, T, Vnmo, V0, eta, v_xy, v_xz, v_yz, v_xyz, arr);
                }
            }
        }

        printf("direct fd : the 8th sweep\n");
        for(int i=n1-1; i>=0; i--){
            for(int j=n2-1; j>=0; j--){
                for(int k=n3-1; k>=0; k--){
                    local_solver(i, j, k, T, Vnmo, V0, eta, v_xy, v_xz, v_yz, v_xyz, arr);
                }
            }
        }       
}

void eikonal_solver(float*** T, float*** Vnmo, float*** V0, float*** eta){
    float*** v_xy = alloc3float(n3,n2,n1);
    float*** v_xz = alloc3float(n3,n2,n1);
    float*** v_yz = alloc3float(n3,n2,n1);
    float*** v_xyz = alloc3float(n3,n2,n1);
    float*** T_old = alloc3float(n3,n2,n1);

    /* Cache the directional phase velocities that appear repeatedly in face updates. */
    get_velocity(Vnmo, V0, eta, v_xy, v_xz, v_yz, v_xyz);

    int** arr = alloc2int(9,6);
    neighbors(arr);

    /* Initialize and then apply the requested number of fast-sweeping iterations. */
    init(T, Vnmo, V0, eta);

    for(int iter=0; iter<iteration; iter++){
        printf("the %dth iteration\n",iter+1);
        memcpy(&T_old[0][0][0], &T[0][0][0], (size_t)n1 * (size_t)n2 * (size_t)n3 * sizeof(float));
        run_fast_sweep(T, Vnmo, V0, eta, v_xy, v_xz, v_yz, v_xyz, arr);

        float max_update = 0.0f;
        for(int i=0; i<n1; i++)
            for(int j=0; j<n2; j++)
                for(int k=0; k<n3; k++)
                    max_update = fmaxf(max_update, fabsf(T[i][j][k] - T_old[i][j][k]));
        printf("SWEEP_MAX_UPDATE %d %.9e\n", iter + 1, max_update);
    }
    free3float(T_old);
    free3float(v_xy); free3float(v_xz); free3float(v_yz); free3float(v_xyz);
    free2int(arr);
}
    
