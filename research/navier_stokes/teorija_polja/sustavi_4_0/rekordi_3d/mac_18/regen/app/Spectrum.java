package hr.drnas.regen;

import java.io.*;
import java.security.*;
import java.util.Locale;

/** Real MAC face fields. The phase shift to cell centres has unit modulus. */
final class Spectrum {
    final int n;
    double u,z;
    final double[] ca, sa, x, y, tr, ti;
    Spectrum(int n) {
        this.n=n;
        ca=new double[n]; sa=new double[n]; x=new double[n]; y=new double[n];
        tr=new double[n]; ti=new double[n];
        for(int i=0;i<n;i++) {
            ca[i]=Math.cos(2*Math.PI*i/n); sa[i]=-Math.sin(2*Math.PI*i/n);
        }
    }

    // Strided mixed radix transform. Use a direct DFT for any remaining prime.
    void fft(int a,int step,int m) {
        if(m==1) return;
        int p=2;
        while(m%p!=0) p++;
        int q=m/p;
        for(int j=0;j<p;j++) fft(a+j*step,step*p,q);
        for(int k=0;k<m;k++) {
            double r=0, im=0;
            for(int j=0;j<p;j++) {
                int i=a+step*(j+p*(k%q)), h=(j*k%m)*(n/m);
                r+=ca[h]*x[i]-sa[h]*y[i]; im+=ca[h]*y[i]+sa[h]*x[i];
            }
            tr[k]=r; ti[k]=im;
        }
        for(int k=0;k<m;k++) { x[a+k*step]=tr[k]; y[a+k*step]=ti[k]; }
    }

    void transform(double[] re,double[] im) {
        for(int s=1;s<=n*n;s*=n) {
            for(int block=0;block<re.length;block+=s*n) for(int j=0;j<s;j++) {
                int b=block+j;
                for(int k=0;k<n;k++) { x[k]=re[b+s*k]; y[k]=im[b+s*k]; }
                fft(0,1,n);
                for(int k=0;k<n;k++) { re[b+s*k]=x[k]; im[b+s*k]=y[k]; }
            }
        }
    }

    double critical(double[] re,double[] im) {
        transform(re,im);
        double sum=0;
        for(int i=0;i<re.length;i++) {
            double l=2*(3-ca[i%n]-ca[i/n%n]-ca[i/(n*n)]);
            double m=(re[i]*re[i]+im[i]*im[i])/re.length/re.length;
            u+=m; z+=l*m*n*n/(4*Math.PI*Math.PI);
            sum+=Math.sqrt(Math.max(0,l))*m;
        }
        return sum*(n/(2*Math.PI));
    }

    static String hex(byte[] data) {
        StringBuilder s=new StringBuilder();
        for(byte v:data) s.append(String.format(Locale.ROOT,"%02x",v&255));
        return s.toString();
    }

    static final class Result {
        String velocitySha;
        double[][] raw;
        double q=Double.NaN,c=Double.NaN;
    }

    Result measure(InputStream source,String sha,int components,boolean transform,boolean tangent) throws Exception {
        Result r=new Result();
        MessageDigest bytes=MessageDigest.getInstance("SHA-256"), velocity=MessageDigest.getInstance("SHA-256");
        try (DataInputStream in=new DataInputStream(new BufferedInputStream(new DigestInputStream(source,bytes),65536))) {
            int m=n*n*n;
            if(tangent)r.raw=new double[3][m];
            double[] re=transform?new double[m]:null, im=transform?new double[m]:null;
            byte[] buf=new byte[32768];
            u=z=0;
            if(transform) r.c=0;
            for(int d=0;d<components;d++) {
                for(int i=0;i<4*m;i+=buf.length) {
                    int len=Math.min(buf.length,4*m-i);
                    in.readFully(buf,0,len);
                    if(d==3) continue;
                    velocity.update(buf,0,len);
                    if(transform) for(int j=0;j<len;j+=4) {
                        float f=Float.intBitsToFloat((buf[j]&255)|((buf[j+1]&255)<<8)|
                                ((buf[j+2]&255)<<16)|(buf[j+3]<<24));
                        if(!Float.isFinite(f)) throw new IOException("Neispravna brzina");
                        if(tangent)r.raw[d][(i+j)/4]=f;
                        re[(i+j)/4]=f; im[(i+j)/4]=0;
                    }
                }
                if(transform && d<3) r.c+=critical(re,im);
            }
            if(in.read()!=-1 || !hex(bytes.digest()).equals(sha)) throw new IOException("SHA-256 ili veličina polja ne odgovara zapisu");
        }
        if(transform) r.q=u*z;
        r.velocitySha=hex(velocity.digest());
        return r;
    }
}
