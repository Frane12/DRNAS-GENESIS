package hr.drnas.regen;

import java.io.IOException;

/** Instantaneous differentiation of the same space-discrete MAC equation at a saved state. */
final class Tangent {
    final Spectrum fft;
    final int n,m;
    final double h,nu;
    final int[][] plus,minus;
    double gamma,perp,d,dr,energy,orth;
    int rank;

    Tangent(Spectrum fft,double nu) {
        this.fft=fft; this.nu=nu; n=fft.n; m=n*n*n; h=2*Math.PI/n;
        plus=new int[3][m]; minus=new int[3][m];
        int stride=1;
        for(int j=0;j<3;j++,stride*=n) for(int x=0;x<m;x++) {
            int k=x/stride%n;
            plus[j][x]=x+stride*(k==n-1?1-n:1);
            minus[j][x]=x+stride*(k==0?n-1:-1);
        }
    }

    void project(double[][] u){
        double[] a=new double[m],b=new double[m];
        for(int j=0;j<3;j++) for(int k=0;k<m;k++)
            a[k]+=(u[j][k]-u[j][minus[j][k]])/h;
        fft.transform(a,b);
        a[0]=b[0]=0;
        for(int k=1;k<m;k++){
            double l=2*(3-fft.ca[k%n]-fft.ca[k/n%n]-fft.ca[k/(n*n)])/(h*h);
            a[k]/=l*m; b[k]/=-l*m;
        }
        fft.transform(a,b); // real part of inverse after conjugating
        for(int j=0;j<3;j++) for(int k=0;k<m;k++)
            u[j][k]-=(a[k]-a[plus[j][k]])/h;
    }

    void addB(double[][] out,double[][] u,double[][] v){
        double[] p=new double[m];
        for(int i=0;i<3;i++) for(int j=0;j<3;j++) {
            for(int k=0;k<m;k++)
                p[k]=(u[j][k]+u[j][plus[i][k]])*(v[i][plus[j][k]]-v[i][k]);
            for(int k=0;k<m;k++) out[i][k]-=(p[k]+p[minus[j][k]])/(4*h);
        }
    }
    void visc(double[][] out,double[][] u) {
        for(int i=0;i<3;i++) for(int j=0;j<3;j++) for(int k=0;k<m;k++)
            out[i][k]+=nu*(u[i][plus[j][k]]+u[i][minus[j][k]]-2*u[i][k])/(h*h);
    }
    double g(double[] v,int j,int k){return (v[plus[j][k]]-v[minus[j][k]])/(2*h);}

    // Solve the 3-dimensional normal equations only on the numerical range.
    double[] shift(double[][] a, double[] rhs){
        double[][] v={{1,0,0},{0,1,0},{0,0,1}};
        double tr=a[0][0]+a[1][1]+a[2][2];
        for(int iter=0;iter<48;iter++) {
            int p=0,q=1;
            for(int i=0;i<3;i++) for(int j=i+1;j<3;j++)
                if(Math.abs(a[i][j])>Math.abs(a[p][q])){p=i;q=j;}
            if(Math.abs(a[p][q])<=1.e-15*tr) break;
            double angle=.5*Math.atan2(2*a[p][q],a[q][q]-a[p][p]);
            double c=Math.cos(angle),s=Math.sin(angle);
            for(double[][] mat:new double[][][]{a,v}) for(double[] row:mat) {
                double x=row[p], y=row[q];row[p]=c*x-s*y;row[q]=s*x+c*y;
            }
            for(int j=0;j<3;j++){
                double x=a[p][j],y=a[q][j];a[p][j]=c*x-s*y;a[q][j]=s*x+c*y;
            }
        }
        double cut=1.e-12*Math.max(a[0][0],Math.max(a[1][1],a[2][2]));
        double[] c=new double[3];
        rank=0;
        for(int j=0;j<3;j++) if(a[j][j]>cut){
            rank++;
            double vtb=0;
            for(int i=0;i<3;i++) vtb+=rhs[i]*v[i][j];
            for(int i=0;i<3;i++) c[i]-=v[i][j]*vtb/a[j][j];
        }
        return c;
    }

    void evaluate(double[][] u) throws IOException {
        project(u);
        double[][] f=new double[3][m],j=new double[3][m];
        addB(f,u,u);visc(f,u);project(f);
        addB(j,u,f);addB(j,f,u);visc(j,f);project(j);
        double[][] gram=new double[3][3];
        double[] rhs=new double[3],g=new double[3];
        double U=0,Z=0;
        d=dr=gamma=perp=energy=orth=0;
        for(int i=0;i<3;i++) for(int k=0;k<m;k++){
            U+=u[i][k]*u[i][k]; energy+=u[i][k]*f[i][k];
            for(int a=0;a<3;a++){
                double du=(u[i][plus[a][k]]-u[i][k])/h; Z+=du*du;
                g[a]=g(u[i],a,k);rhs[a]+=g[a]*f[i][k];
            }
            for(int a=0;a<3;a++) for(int b=0;b<3;b++)gram[a][b]+=g[a]*g[b];
        }
        double[] c=shift(gram,rhs),err=new double[3];
        for(int i=0;i<3;i++) for(int k=0;k<m;k++){
            double r=f[i][k], q=j[i][k];
            for(int a=0;a<3;a++){
                g[a]=g(u[i],a,k);
                r+=c[a]*g[a]; q+=c[a]*g(f[i],a,k);
            }
            for(int a=0;a<3;a++)err[a]+=r*g[a];
            d+=f[i][k]*f[i][k];dr+=r*r;
            gamma-=f[i][k]*j[i][k];perp-=r*q;
        }
        for(double e:err) orth=Math.max(orth,Math.abs(e)/m);
        energy=(energy+nu*Z)/m;
        if(!(d>0 && dr>0 && U>0)) throw new IOException("Neodređen smjer na snimci");
        gamma=gamma/d+3*nu*Z/U;perp=perp/dr+3*nu*Z/U;
        d/=m;dr/=m;
        if(!Double.isFinite(gamma+perp) || dr>d*(1+1e-8))
            throw new IOException("Neodređena projekcija na snimci");
    }
}
