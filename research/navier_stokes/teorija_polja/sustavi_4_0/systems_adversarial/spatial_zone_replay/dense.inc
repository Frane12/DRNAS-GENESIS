 if(k>=1024*sub && k<=1088*sub){
  string id=to_string(N)+"_"+to_string(k)+".f64";
  V buf(B); FILE* fz=fopen(("parcel/u_"+id).c_str(),"wb"); if(!fz)exit(21);
  for(int l=0;l<3;l++){LOOP{IDX;buf[j]=v[l*M+i];} fwrite(buf.data(),sizeof(double),B,fz);} fclose(fz);
  if(k==1024*sub||k==1056*sub||k==1088*sub){
   FILE* fg=fopen(("parcel/g_"+id).c_str(),"wb");if(!fg)exit(22);
   for(int l=0;l<3;l++){LOOP{IDX;buf[j]=g[l*M+i];}fwrite(buf.data(),sizeof(double),B,fg);}fclose(fg);
  }
 }
 if(k%sub==0 && (k/sub)%2==0){
  int step=k/sub;
  string suffix=to_string(N)+"_"+to_string(sub)+"_"+to_string(step)+".f64";
  bool knot=(step==1024||step==1056||step==1088);
  string name="snap/u_"+suffix;
  FILE* fp=fopen(name.c_str(),knot?"rb":"wb");if(!fp)exit(4);
  V buf(B);
  for(int l=0;l<3;l++){
   if(knot){
    if(fread(buf.data(),sizeof(double),B,fp)!=(size_t)B)exit(5);
    LOOP{IDX;if(v[l*M+i]!=buf[j])exit(6);}
   }else{
    LOOP{IDX;buf[j]=v[l*M+i];}
    fwrite(buf.data(),sizeof(double),B,fp);
   }
  }
  fclose(fp);
  if(knot){
   fp=fopen(("snap/p_"+suffix).c_str(),"wb");if(!fp)exit(7);
   fwrite(p.data(),sizeof(double),B,fp);fclose(fp);
  }
 }
