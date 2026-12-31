 // Same native symbol L as the pressure projection. Normal faces use DST-I,
 // tangent axes DCT-II. Include the exceptional zero cosine normalization.
 const int len=(n-1)*n*n;
 V field(len), tangent(len), lambda(3*len), rad(3*len), weight(3*len);
 void* plans[2][3];
 for(int l=0;l<3;l++){
   int dim[3]={n,n,n},kind[3]={5,5,5};dim[l]--;kind[l]=7;
   for(int a0=0;a0<2;a0++){
     auto ptr=a0?tangent.data():field.data();
     plans[a0][l]=fftw_plan_r2r_3d(dim[2],dim[1],dim[0],ptr,ptr,kind[2],kind[1],kind[0],64);
   }
   for(int i=0;i<len;i++){
     int r[3]={i%dim[0],i/dim[0]%dim[1],i/(dim[0]*dim[1])};
     int j=l*len+i; double w=1./(8.*B*B),rr=0,dd=0;
     for(int q=0;q<3;q++){
       int z=r[q]+(q==l);
       if(z==0)w*=.5;
       rr+=z*z;dd+=pow(2*ih*sin(.5*h*z),2);
     }
     rad[j]=sqrt(rr);lambda[j]=dd;weight[j]=w;
   }
 }
 const double start=35.09538550185524,stop=38.935385501855386;
 const bool late=string(argv[3])!="-";
 if(late){
   if(N!=96)return 3;
   FILE*fp=fopen(argv[3],"rb");if(!fp)return 4;
   V tmp(B);
   for(int l=0;l<3;l++){
     if(fread(tmp.data(),sizeof(double),B,fp)!=(size_t)B)return 5;
     LOOP {IDX;u[l*M+i]=tmp[j];}
   }
   fclose(fp);
 }
 const int pre=late?0:1800*sub,post=128*sub;
 double R=0,Z0=0;
 puts("step,t,E,Z,P,D,Y,R,div,work,prms,band,K,ZL,PL,DL,ZM,PM,DM,ZH,PH,DH,Zs,Ps,Ds,dZsdK,tailD");
 auto measure=[&](V& v,int k,double t){
   double E=0,Z=0,D=0,Y=0,div=0,work=0,prms=0;
   LOOP {IDX;double tr=0;
    for(int l=0;l<3;l++){
      double* c=v.data()+l*M+i;
      double f=g[i+l*M],L=ih*ih*(6*c[0]-c[1]-c[-1]-c[m]-c[-m]-c[m*m]-c[-m*m]);
      E+=c[0]*c[0]; Z+=c[0]*L; D+=nu*L*L;Y+=f*L;
      work+=c[0]*(f+nu*L);
      tr+=ih*(c[0]-c[-d[l]]);
    }
    div+=tr*tr;prms+=p[j]*p[j];
   }
   E/=2*B;Z/=2*B;D/=B;Y/=B;
   if(!isfinite(Z)||!isfinite(Y)||Z<=0)exit(8);
   R=max(R,Z);if(!k)Z0=Z;
   bool sample=(k<pre?k%4==0:(k-pre)%2==0);
   double K=4*pow(R/Z0,.3);
   printf("%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.8g,%.8g,%.10g,%d,%.17g",
       k,t,E,Z,Y+D,D,Y,R,sqrt(div/B),work/B,sqrt(prms/B),int(sample),K);
   if(sample){
    double bins[4][3]={},der=0,tail=0;
    for(int l=0;l<3;l++){
      int at=0;
      LOOP {IDX;if((l==0?x:l==1?y:z)==n-1)continue;
        field[at]=v[l*M+i];tangent[at]=g[l*M+i];++at;
      }
      fftw_execute(plans[0][l]);fftw_execute(plans[1][l]);
      for(int i=0;i<len;i++){
        int id=len*l+i;double L=lambda[id],w=weight[id],r=rad[id];
        double z=.5*L*w*field[i]*field[i],loss=2*nu*L*z,prod=L*w*field[i]*tangent[i]+loss;
        int bnd=r<4?0:r<16?1:2;
        bins[bnd][0]+=z;bins[bnd][1]+=prod;bins[bnd][2]+=loss;
        if(r>=N/3.)tail+=loss;
        double x0=4*r/K-3;
        if(x0>0){
          // squared multiplier. Smoothstep for .75K < r < K.
          double q=x0>=1?1:x0*x0*(3-2*x0);
          bins[3][0]+=q*z;bins[3][1]+=q*prod;bins[3][2]+=q*loss;
          if(x0<1)der-=24*z*x0*(1-x0)*r/(K*K);
        }
      }
    }
    for(auto &row:bins)for(auto val:row)printf(",%.17g",val);
    printf(",%.17g,%.17g\n",der,tail);
   }else puts(",,,,,,,,,,,,,,");
   if(k%64==0)fflush(stdout);
 };
