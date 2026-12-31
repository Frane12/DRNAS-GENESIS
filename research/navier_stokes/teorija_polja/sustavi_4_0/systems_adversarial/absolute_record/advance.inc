  if(k>=0)measure(v,k,t);
 };
 auto timeAt=[&](int k){
  if(k<pre)return start*k/pre;
  return start+(stop-start)*(k-pre)/post;
 };
 for(int k=0;k<pre+post;k++){
   double t=timeAt(k),dt=timeAt(k+1)-t;
   rhs(u,k,t);
   for(int i=0;i<3*M;i++)a[i]=u[i]+dt*g[i];
   rhs(a,-1,t);
   for(int i=0;i<3*M;i++)b[i]=.75*u[i]+.25*(a[i]+dt*g[i]);
   rhs(b,-1,t);
   for(int i=0;i<3*M;i++)u[i]=(u[i]+2*(b[i]+dt*g[i]))/3.;
 }
 rhs(u,pre+post,stop);
 for(auto &group:plans)for(auto f:group)fftw_destroy_plan(f);
 fftw_destroy_plan(fw);fftw_destroy_plan(bw);
}
