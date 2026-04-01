#include "cstd.h"
#include "eikonal.h"

float shooting_method(float x0, float y0, float z0, float x1, float y1, float z1, float Vnmoc, float V0c, float eta);
void eikonal_solver(eikonal_t* eik);

static int read_3d_binary_float(const char *filename, float ***arr, int n1, int n2, int n3) {
    FILE *fp = fopen(filename, "rb");
    if (!fp) return 0;

    if (fseek(fp, 0, SEEK_END) != 0) { fclose(fp); return 0; }
    long file_size = ftell(fp);
    if (file_size < 0) { fclose(fp); return 0; }
    rewind(fp);

    long expected_size = (long)n1 * (long)n2 * (long)n3 * (long)sizeof(float);
    if (file_size != expected_size) { fclose(fp); return 0; }

    size_t nxyz = (size_t)n1 * (size_t)n2 * (size_t)n3;
    if (fread(&arr[0][0][0], sizeof(float), nxyz, fp) != nxyz) {
        fclose(fp);
        return 0;
    }

    fclose(fp);
    return 1;
}

static int write_3d_binary_float(const char *filename, float ***arr, int n1, int n2, int n3) {
    FILE *fp = fopen(filename, "wb");
    if (!fp) {
        warn("Failed to open %s for writing.", filename);
        return 0;
    }

    size_t total = (size_t)n1 * (size_t)n2 * (size_t)n3;
    int ok = fwrite(&arr[0][0][0], sizeof(float), total, fp) == total;
    fclose(fp);

    if (!ok) {
        warn("Failed to write the full volume to %s.", filename);
    }
    return ok;
}

void main(int argc, char *argv[]){
    eikonal_t* eik;
    initargs(argc,argv);

    eik = (eikonal_t*)malloc(sizeof(eikonal_t));

    if(!getparint("n1",&eik->n1)) eik->n1=101;
    if(!getparint("n2",&eik->n2)) eik->n2=101;
    if(!getparint("n3",&eik->n3)) eik->n3=51;
    if(!getparfloat("h1",&eik->h1)) eik->h1=100.0;
    if(!getparfloat("h2",&eik->h2)) eik->h2=100.0;
    if(!getparfloat("h3",&eik->h3)) eik->h3=100.0;
    if(!getparfloat("x_source",&eik->x_source)) eik->x_source=6000.;
    if(!getparfloat("y_source",&eik->y_source)) eik->y_source=5000.;
    if(!getparfloat("z_source",&eik->z_source)) eik->z_source=2000.;
    if(!getparint("niter",&eik->niter)) eik->niter=1;
    if(!getparfloat("epsilon",&eik->epsilon)) eik->epsilon=1.0e-4;

    int n1 = eik->n1, n2 = eik->n2, n3 = eik->n3;
    float h1 = eik->h1, h2 = eik->h2, h3 = eik->h3;
    float x_source = eik->x_source, y_source = eik->y_source, z_source = eik->z_source;

    eik->Vnmo = alloc3float(n3,n2,n1);
    eik->V0 = alloc3float(n3,n2,n1);
    eik->eta = alloc3float(n3,n2,n1);
    eik->T = alloc3float(n3,n2,n1);
    eik->TT = alloc3float(n3,n2,n1);

    float*** Vp = alloc3float(n3,n2,n1);
    float*** epsilon3d = alloc3float(n3,n2,n1);
    float*** delta3d = alloc3float(n3,n2,n1);

    int default_mode;
    char *vp_file = "Vp.bin";
    char *eps_file = "epsilon.bin";
    char *del_file = "delta.bin";

    if(!getparint("default",&default_mode)) default_mode = 1;
    getparstring("Vp",&vp_file);
    getparstring("epsilon_file",&eps_file);
    getparstring("delta_file",&del_file);

    int external_ok = 0;
    if (default_mode) {
        int ok_vp  = read_3d_binary_float(vp_file,  Vp,        n1, n2, n3);
        int ok_eps = read_3d_binary_float(eps_file, epsilon3d, n1, n2, n3);
        int ok_del = read_3d_binary_float(del_file, delta3d,   n1, n2, n3);
        external_ok = (ok_vp && ok_eps && ok_del);

        if (!external_ok) {
            warn("External Vp/epsilon/delta load failed or size mismatch, fallback to default constants.");
        }
    }

    if (!external_ok) {
        for(int i=0; i<n1; i++)
            for(int j=0; j<n2; j++)
                for(int k=0; k<n3; k++){
                    Vp[i][j][k] = 2000.0f;
                    epsilon3d[i][j][k] = 0.59375f;
                    delta3d[i][j][k] = 0.28125f;
                }
    }

    for(int i=0; i<n1; i++)
        for(int j=0; j<n2; j++)
            for(int k=0; k<n3; k++){
                float vp = Vp[i][j][k];
                float eps = epsilon3d[i][j][k];
                float del = delta3d[i][j][k];
                float denom = 1.0f + 2.0f * del;

                // Paper parameters: V0 is the vertical velocity, Vnmo is the
                // NMO velocity, and eta = (epsilon - delta) / (1 + 2 delta).
                eik->V0[i][j][k] = vp;
                if (fabs(denom) < 1e-8f) {
                    eik->eta[i][j][k] = 0.0f;
                } else {
                    eik->eta[i][j][k] = (eps - del) / denom;
                }
                if (denom < 0.0f) denom = 0.0f;
                eik->Vnmo[i][j][k] = vp * sqrtf(denom);
            }

    clock_t start,end;
    float CPU_time_used;
    start=clock();

    eikonal_solver(eik);

    end=clock();
    CPU_time_used=(float)(end-start)/CLOCKS_PER_SEC;
    printf("CPU_time_used=%f\n",CPU_time_used);

    write_3d_binary_float("traveltime.bin", eik->T, n1, n2, n3);
    write_3d_binary_float("T0.bin", eik->T0, n1, n2, n3);
    write_3d_binary_float("tau.bin", eik->tau, n1, n2, n3);
    write_3d_binary_float("coeff_a.bin", eik->coeff_a, n1, n2, n3);
    write_3d_binary_float("coeff_b.bin", eik->coeff_b, n1, n2, n3);
    write_3d_binary_float("coeff_c.bin", eik->coeff_c, n1, n2, n3);
    write_3d_binary_float("coeff_d.bin", eik->coeff_d, n1, n2, n3);
    write_3d_binary_float("coeff_e.bin", eik->coeff_e, n1, n2, n3);

    if (!external_ok) {
        for(int i=0; i<n1; i++)
            for(int j=0; j<n2; j++)
                for(int k=0; k<n3; k++){
                    float x1 = i*h1, y1 = j*h2, z1 = k*h3;
                    float dx = x1 - x_source, dy = y1 - y_source, dz = z1 - z_source;
                    float v = shooting_method(x_source, y_source, z_source, x1, y1, z1,
                                              eik->Vnmo[i][j][k], eik->V0[i][j][k], eik->eta[i][j][k]);
                    float r = sqrt(dx*dx + dy*dy + dz*dz);
                    eik->TT[i][j][k] = r / v;
                }

        float*** error = alloc3float(n3,n2,n1);
        for(int i=0; i<n1; i++)
            for(int j=0; j<n2; j++)
                for(int k=0; k<n3; k++)
                    error[i][j][k] = fabs(eik->TT[i][j][k]-eik->T[i][j][k]);

        write_3d_binary_float("realtime.bin", eik->TT, n1, n2, n3);
        write_3d_binary_float("error.bin", error, n1, n2, n3);

        float err_l_infinity = 0, err_l1 = 0;
        for(int i=0; i<n1; i++)
            for(int j=0; j<n2; j++)
                for(int k=0; k<n3; k++){
                    float err = fabs(eik->T[i][j][k] - eik->TT[i][j][k]);
                    err_l_infinity = fmax(err_l_infinity, err);
                    err_l1 += err;
                }
        err_l1 = err_l1 / (n1 * n2 * n3);
        printf("MAX_ERR = %f, AVERAGE_ERR = %f\n", err_l_infinity, err_l1);

        free3float(error);
    } else {
        printf("External model loaded successfully, skip shooting-method and error evaluation.\n");
    }

    free3float(Vp);
    free3float(epsilon3d);
    free3float(delta3d);

    free3float(eik->Vnmo); free3float(eik->V0); free3float(eik->eta);
    free3float(eik->T0); free3float(eik->tau);
    free3float(eik->coeff_a); free3float(eik->coeff_b); free3float(eik->coeff_c); free3float(eik->coeff_d); free3float(eik->coeff_e);
    free3float(eik->T); free3float(eik->TT);
    free(eik);
}
