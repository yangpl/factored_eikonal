typedef struct {
  float h1, h2, h3;
  int n1, n2, n3;
  float x_source, y_source, z_source;
  int niter, nfpi;
  float epsilon;
  float*** Vnmo;
  float*** V0;
  float*** eta;

  float*** T;
  float*** TT;
  float*** T0;
  float*** px0;
  float*** py0;
  float*** pz0;
  float*** tau;
  float*** coeff_a;
  float*** coeff_b;
  float*** coeff_c;
  float*** coeff_d;
  float*** coeff_e;
  float*** px;
  float*** py;
  float*** pz;
  float*** rhs;
  
  float*** v_z;
  float*** v_xy;
  float*** v_xz;
  float*** v_yz;
  float*** v_xyz;

  int** neigh;
  
} eikonal_t;
