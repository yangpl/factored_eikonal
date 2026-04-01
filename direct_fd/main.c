#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include "cstd.h"

static const float DEFAULT_VP = 2000.0f;
static const float DEFAULT_EPSILON = 0.59375f;
static const float DEFAULT_DELTA = 0.28125f;

extern float h1, h2, h3;
extern int n1, n2, n3;
extern float x_source, y_source, z_source;
extern int iteration;

float shooting_method(
    float x0, float y0, float z0, float x1, float y1, float z1,
    float Vnmoc, float V0c, float eta
);

void eikonal_solver(float ***T, float ***Vnmo, float ***V0, float ***eta);

/* Read a contiguous n1 x n2 x n3 float volume into the preallocated grid. */
static int read_3d_binary_float(
    const char *filename, float ***arr, int n1, int n2, int n3
) {
    FILE *fp = fopen(filename, "rb");
    if (!fp) return 0;

    if (fseek(fp, 0, SEEK_END) != 0) {
        fclose(fp);
        return 0;
    }
    long file_size = ftell(fp);
    if (file_size < 0) {
        fclose(fp);
        return 0;
    }
    rewind(fp);

    long expected_size = (long)n1 * (long)n2 * (long)n3 * (long)sizeof(float);
    if (file_size != expected_size) {
        fclose(fp);
        return 0;
    }

    if (fread(&arr[0][0][0], sizeof(float), (size_t)n1 * (size_t)n2 * (size_t)n3, fp)
        != (size_t)n1 * (size_t)n2 * (size_t)n3) {
        fclose(fp);
        return 0;
    }

    fclose(fp);
    return 1;
}

static int write_3d_binary_float(
    const char *filename, float ***arr, int n1, int n2, int n3
) {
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

static void fill_default_model(float ***Vp, float ***epsilon, float ***delta) {
    for (int i = 0; i < n1; ++i) {
        for (int j = 0; j < n2; ++j) {
            for (int k = 0; k < n3; ++k) {
                Vp[i][j][k] = DEFAULT_VP;
                epsilon[i][j][k] = DEFAULT_EPSILON;
                delta[i][j][k] = DEFAULT_DELTA;
            }
        }
    }
}

static void build_thomsen_model(
    float ***Vp, float ***epsilon, float ***delta,
    float ***Vnmo, float ***V0, float ***eta
) {
    /* Convert Thomsen parameters into the VTI quantities used by the solver. */
    for (int i = 0; i < n1; ++i) {
        for (int j = 0; j < n2; ++j) {
            for (int k = 0; k < n3; ++k) {
                float vp = Vp[i][j][k];
                float eps = epsilon[i][j][k];
                float del = delta[i][j][k];
                float denom = 1.0f + 2.0f * del;
                float nmo_factor = fmaxf(denom, 0.0f);

                eta[i][j][k] = fabsf(denom) < 1.0e-8f ? 0.0f : (eps - del) / denom;
                V0[i][j][k] = vp;
                Vnmo[i][j][k] = vp * sqrtf(nmo_factor);
            }
        }
    }
}

static void evaluate_default_model_error(
    float ***t, float ***tt, float ***Vnmo, float ***V0, float ***eta
) {
    /*
     * The paper uses the homogeneous shooting solution as the reference field
     * for validation in the constant-model test. Recompute it here so the
     * direct FD result can be compared pointwise against the analytic-style
     * background solution.
     */
    float x0 = x_source;
    float y0 = y_source;
    float z0 = z_source;

    for (int i = 0; i < n1; ++i) {
        for (int j = 0; j < n2; ++j) {
            for (int k = 0; k < n3; ++k) {
                float x1 = i * h1;
                float y1 = j * h2;
                float z1 = k * h3;
                float dx = x1 - x0;
                float dy = y1 - y0;
                float dz = z1 - z0;
                float v = shooting_method(x0, y0, z0, x1, y1, z1, Vnmo[i][j][k], V0[i][j][k], eta[i][j][k]);
                float r = sqrtf(dx * dx + dy * dy + dz * dz);
                tt[i][j][k] = r / v;
            }
        }
    }

    write_3d_binary_float("realtime.bin", tt, n1, n2, n3);

    float ***arr = alloc3float(n3, n2, n1);
    float aver_err = 0.0f;
    float max_err = 0.0f;

    for (int i = 0; i < n1; ++i) {
        for (int j = 0; j < n2; ++j) {
            for (int k = 0; k < n3; ++k) {
                float err = fabsf(t[i][j][k] - tt[i][j][k]);
                arr[i][j][k] = err;
                max_err = fmaxf(max_err, err);
                aver_err += err;
            }
        }
    }

    write_3d_binary_float("error.bin", arr, n1, n2, n3);
    free3float(arr);

    aver_err /= (float)(n1 * n2 * n3);
    printf("max_err : %f       aver_err: %f\n", max_err, aver_err);
}

int main(int argc, char *argv[]) {
    initargs(argc, argv);
    if (!getparint("n1", &n1)) n1 = 101;
    if (!getparint("n2", &n2)) n2 = 101;
    if (!getparint("n3", &n3)) n3 = 51;
    if (!getparfloat("h1", &h1)) h1 = 100.0f;
    if (!getparfloat("h2", &h2)) h2 = 100.0f;
    if (!getparfloat("h3", &h3)) h3 = 100.0f;
    if (!getparfloat("x_source", &x_source)) x_source = 6000.0f;
    if (!getparfloat("y_source", &y_source)) y_source = 5000.0f;
    if (!getparfloat("z_source", &z_source)) z_source = 2000.0f;
    if (!getparint("iteration", &iteration)) iteration = 1;

    int use_external_model;
    char *vp_file = "Vp.bin";
    char *eps_file = "epsilon.bin";
    char *del_file = "delta.bin";
    if (!getparint("use_external_model", &use_external_model)) use_external_model = 1;
    getparstring("vp_file", &vp_file);
    getparstring("eps_file", &eps_file);
    getparstring("del_file", &del_file);

    float ***Vnmo = alloc3float(n3, n2, n1);
    float ***V0 = alloc3float(n3, n2, n1);
    float ***eta = alloc3float(n3, n2, n1);
    float ***Vp = alloc3float(n3, n2, n1);
    float ***epsilon = alloc3float(n3, n2, n1);
    float ***delta = alloc3float(n3, n2, n1);
    float ***t = alloc3float(n3, n2, n1);
    float ***tt = alloc3float(n3, n2, n1);

    int external_ok = 0;
    if (use_external_model) {
        int ok_vp = read_3d_binary_float(vp_file, Vp, n1, n2, n3);
        int ok_eps = read_3d_binary_float(eps_file, epsilon, n1, n2, n3);
        int ok_del = read_3d_binary_float(del_file, delta, n1, n2, n3);
        external_ok = (ok_vp && ok_eps && ok_del);
        if (!external_ok) {
            warn("External model loading failed or size mismatch, fallback to default constants.");
        }
    }

    if (!external_ok) {
        /* Match the paper's constant-model experiment when no external model is provided. */
        fill_default_model(Vp, epsilon, delta);
    }

    build_thomsen_model(Vp, epsilon, delta, Vnmo, V0, eta);

    clock_t start, end;
    float CPU_time_used;
    start = clock();

    eikonal_solver(t, Vnmo, V0, eta);

    end = clock();
    CPU_time_used = (float)(end - start) / CLOCKS_PER_SEC;
    printf("CPU_time_used=%f\n", CPU_time_used);

    write_3d_binary_float("traveltime.bin", t, n1, n2, n3);

    if (!external_ok) {
        evaluate_default_model_error(t, tt, Vnmo, V0, eta);
    } else {
        printf("External model loaded successfully, skip shooting-method and error evaluation.\n");
    }

    free3float(Vnmo);
    free3float(V0);
    free3float(eta);
    free3float(Vp);
    free3float(epsilon);
    free3float(delta);
    free3float(t);
    free3float(tt);
    return 0;
}
