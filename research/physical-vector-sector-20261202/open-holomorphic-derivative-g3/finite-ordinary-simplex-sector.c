#include <stddef.h>

double finite_sector(int n, size_t points, const double *restrict x,
                     const double *restrict w, const double *restrict route,
                     const double *restrict dist, int terms,
                     const int *restrict exps, const double *restrict coef,
                     double *out_im) {
    double sr=0., si=0.;
    for (size_t i=0;i<points;++i) {
        double v[6], shift[4]={0.,0.,0.,0.};
        for (int a=0;a<n;++a) {
            v[a]=x[a*points+i];
            for (int j=0;j<4;++j) shift[j]-=route[a*4+j]*v[a];
        }
        double mass=0.;
        for (int a=0;a<n;++a)
            for (int b=a+1;b<n;++b) mass+=dist[a*n+b]*v[a]*v[b];
        double inv=1./mass, mp[7]={1.};
        for (int k=1;k<=n-2;++k) mp[k]=mp[k-1]*inv;
        double power[4][9];
        for (int j=0;j<4;++j) {
            power[j][0]=1.;
            for (int k=1;k<=2*n-5;++k) power[j][k]=power[j][k-1]*shift[j];
        }
        double vr=0.,vi=0.;
        for (int k=0;k<terms;++k) {
            const int *e=exps+k*5;
            double mon=mp[e[4]]*power[0][e[0]]*power[1][e[1]]*
                       power[2][e[2]]*power[3][e[3]];
            vr+=coef[2*k]*mon;
            vi+=coef[2*k+1]*mon;
        }
        sr+=w[i]*vr;
        si+=w[i]*vi;
    }
    *out_im=si;
    return sr;
}
