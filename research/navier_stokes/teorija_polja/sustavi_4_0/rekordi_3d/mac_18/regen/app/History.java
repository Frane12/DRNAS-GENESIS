package hr.drnas.regen;

import java.io.*;
import java.util.*;
import java.util.zip.*;

/** MAC18 observation only. No changes to the state, step, or pressure projection. */
final class History {
    static final class Sample {
        double t,u,z,y,a,q,kappa,omega,pdot,q4,d,i,rate,lo,hi,c=Double.NaN;
        int flags, direction;
        double floor=Double.NaN;
        double qFFT=Double.NaN, gamma=Double.NaN,perp=Double.NaN,shift=Double.NaN,dRatio=Double.NaN;
        int rank=-1;
        double w(double v) { return v*(1-v*v/qFFT); }
    }
    static final class Episode {
        int begin,end,sign;
        Episode(int b,int e,int s){ begin=b;end=e;sign=s; }
    }

    final ArrayList<Sample> samples=new ArrayList<>();
    final ArrayList<Episode> episodes=new ArrayList<>();
    final ArrayList<Integer> hits=new ArrayList<>();
    final ArrayList<Integer> saved=new ArrayList<>();
    final double[] low=new double[7], high=new double[7];
    int fieldCount,n,scene,flagged,firstWarning=-1,worst,turns,cycles,negativeCycles,zeros;
    double nu,energyError,positive,negative,firstRepayment=Double.NaN;
    String sha="",source="";
    boolean replay;
    Sample first(){ return samples.get(0); }
    Sample last(){ return samples.get(samples.size()-1); }

    interface Files { InputStream open(String name) throws IOException; }
    static void require(boolean ok,String msg) throws IOException {
        if(!ok) throw new IOException(msg);
    }
    static History zip(File archive) throws Exception {
        try(ZipFile zip=new ZipFile(archive)) {
            Set<String> names=new HashSet<>();
            Enumeration<? extends ZipEntry> it=zip.entries();
            while(it.hasMoreElements()) {
                require(names.size()<50000 && names.add(it.nextElement().getName()),"Neispravne putanje u ZIP-u");
            }
            Files files=name->{
                ZipEntry e=zip.getEntry(name);
                require(e!=null && e.getSize()>=0 && e.getSize()<=512L*1024*1024,"Nedostaje ili je prevelika datoteka "+name);
                return zip.getInputStream(e);
            };
            Properties p=new Properties();
            try(InputStream s=files.open("lab/transit.txt")) { p.load(new ByteArrayInputStream(limited(s,8192))); }
            require("MAC18".equals(p.getProperty("format")) && "full".equals(p.getProperty("Z"))
                    && "true".equals(p.getProperty("fields_included")) && "0".equals(p.getProperty("missed"))
                    && "".equals(p.getProperty("issue")), "Potreban je potpuni MAC18 ZIP bez preskočenih snimki.");
            History h=read(files);
            require(h.fieldCount==Integer.parseInt(p.getProperty("fields"))
                    && h.samples.size()==Integer.parseInt(p.getProperty("last_k"))+1
                    && h.nu==Double.parseDouble(p.getProperty("nu_fp32")), "Neslaganje broja koraka ili ν");
            return h;
        }
    }

    static byte[] limited(InputStream in,int max) throws IOException {
        ByteArrayOutputStream out=new ByteArrayOutputStream();
        byte[] buf=new byte[4096];
        int k;
        while((k=in.read(buf))>=0) {
            require(out.size()+k<=max,"Predug zapis");
            out.write(buf,0,k);
        }
        return out.toByteArray();
    }
    static History local(File file) throws Exception {
        File dir=new File(file.getParentFile(),file.getName()+".lab");
        long length=file.length();
        History h=read(key->new FileInputStream(key.equals("history.csv")?file:new File(dir,key.substring(4))));
        require(length==file.length(),"Serija se još zapisuje. Pauziraj i pokušaj ponovno.");
        return h;
    }

    static final class Csv implements Closeable {
        final Reader in;
        final Map<String,Integer> keys=new HashMap<>();
        String[] row;
        int count;
        Csv(InputStream stream) throws IOException {
            in=new BufferedReader(new InputStreamReader(stream,"UTF-8"),65536);
            try {
                require(next(),"Prazna tablica");
                count=row.length;
                for(int i=0;i<count;i++) require(keys.put(row[i],i)==null,"Ponovljen stupac");
            } catch(IOException ex) { close();throw ex; }
        }
        boolean next() throws IOException {
            StringBuilder b=new StringBuilder();
            int ch;
            while((ch=in.read())!=-1 && ch!='\n') {
                require(b.length()<98304,"Predug redak");
                if(ch!='\r') b.append((char)ch);
            }
            if(ch==-1 && b.length()==0) return false;
            row=b.toString().split(",",-1);
            require(count==0 || row.length==count,"Nedovršen ili nepoznat redak");
            return true;
        }
        String text(String key) throws IOException {
            Integer i=keys.get(key);
            require(i!=null,"Nedostaje stupac "+key);
            return row[i];
        }
        double val(String k) throws IOException {
            double x=Double.parseDouble(text(k));
            require(Double.isFinite(x),"Nevažeća vrijednost "+k);
            return x;
        }
        public void close() throws IOException { in.close(); }
    }

    void bounds() {
        // Exact min/max of sqrt(lambda_MAC) for each physical shell on this grid.
        Arrays.fill(low,Double.POSITIVE_INFINITY);
        double[] a=new double[n/2+1];
        for(int i=0;i<a.length;i++) a[i]=Math.pow(n/Math.PI*Math.sin(i*Math.PI/n),2);
        for(int i=0;i<a.length;i++) for(int j=0;j<=i;j++) for(int k=0;k<=j;k++) {
            int m=i*i+j*j+k*k, b=0;
            while(b<6 && m>=(4<<(2*b))) b++;
            double v=Math.sqrt(a[i]+a[j]+a[k]);
            low[b]=Math.min(low[b],v); high[b]=Math.max(high[b],v);
        }
    }

    static History read(Files f) throws Exception {
        History h=new History();
        try(Csv log=new Csv(f.open("history.csv")); Csv obs=new Csv(f.open("lab/feedback.csv"));
                Csv bands=new Csv(f.open("lab/band_dynamics.csv"))) {
            while(log.next()) {
                int k=h.samples.size();
                require(k<50000 && obs.next() && obs.val("k")==k && log.val("k")==k,"Prekid niza koraka");
                if(k==0) {
                    h.n=(int)log.val("N"); h.scene=(int)log.val("scene");
                    h.nu=(float)log.val("nu");
                    require(h.n>=16 && h.n<=160 && h.n%2==0 && h.nu>0 && Double.isFinite(h.nu),"N ili ν izvan raspona");
                    h.bounds();
                }
                require(log.val("N")==h.n && log.val("scene")==h.scene && log.val("dim")==3
                        && (float)log.val("nu")==h.nu,"Promjena pokusa ili parametara");
                h.add(log,obs,bands,k);
            }
            require(!obs.next() && !bands.next() && h.samples.size()>1,"Nepotpun zapis, zaustavi pokus i ponovno spremi.");
        }
        h.fields(f);
        h.summarize();
        return h;
    }

    void add(Csv log,Csv obs,Csv bands,int k) throws IOException {
        Sample s=new Sample();
        s.t=obs.val("t");
        double dt=k==0?0:s.t-last().t;
        require(s.t==log.val("t") && (k==0?s.t==0:dt>0)
                && Math.abs(dt-obs.val("dt"))<1e-10,"Vremenska mreža");
        s.u=2*log.val("energy_mean"); s.z=obs.val("Z"); s.y=obs.val("Y");
        s.a=log.val("D")/nu; s.omega=log.val("omega_max");
        s.q4=obs.val("Q4"); s.pdot=obs.val("dp_rms");
        double nn=obs.val("N2"), rr=obs.val("R2");
        s.d=nn-nu*s.y-nu*nu*s.a;
        s.q=s.u*s.z; s.kappa=s.u*s.a/(s.z*s.z);
        require(s.u>0 && s.z>0 && s.a>0 && s.d>0 && Double.isFinite(s.q) && Double.isFinite(s.kappa)
                && s.d>1e-10*(nn+nu*Math.abs(s.y)+nu*nu*s.a),"Nulti ili numerički neodređen smjer");
        require(Math.abs(s.z-2*log.val("enstrophy_mean"))<1e-6*s.z
                && Math.abs(s.y-2*log.val("Y"))<1e-6*(1+Math.abs(s.y))
                && Math.abs(nn-rr-2*nu*s.y)<1e-5*(nn+rr+1e-18),"Neslaganje Z, Y ili N²−R²");
        // Project the tangent onto mutually orthogonal band velocities and
        // the part of Lu outside their span. All are orthogonal to G_i u.
        double u=0,z=0,base=0,residual=s.a,work=.5*s.y,flux=0;
        for(int b=0;b<7;b++) {
            require(bands.next() && bands.val("band")==b && bands.val("k")==k && bands.val("t")==s.t,
                    "Pomak pojasa između koraka");
            double m=2*bands.val("E"), a=bands.val("Z");
            require(m>=0 && a>=0 && (m==0?a==0:Double.isFinite(low[b]) &&
                    a>=m*low[b]*low[b]*(1-1e-5) && a<=m*high[b]*high[b]*(1+1e-5)),"Neispravna ljuska");
            u+=m; z+=a;
            if(m>0) {
                double flow=bands.val("F");
                flux+=flow;
                double p=flow-nu*a;
                base+=p*p/m;
                residual-=a*a/m;
                work-=a*p/m;
                s.lo+=(a+m*low[b]*high[b])/(low[b]+high[b]);
                s.hi+=Math.sqrt(a*m);
            }
        }
        require(Math.abs(u-s.u)<5e-5*s.u && Math.abs(z-s.z)<5e-5*s.z && s.lo<=s.hi*(1+1e-5),
                "Ne zatvara se bilanca pojaseva");
        require(Math.abs(flux)<=1.e-5*Math.sqrt(s.u*nn)+1.e-13 && residual>=-1.e-5*s.a,
                "Neslaganje prijenosa ili momenta A");
        // Positive ridge weakens the exact Gram bound and avoids small denominators.
        s.floor=Math.max(nu*nu*s.z*s.z/s.u, base+work*work/(Math.max(0,residual)+1.e-3*s.a));
        require(s.floor>0 && s.floor<=s.d*(1+1e-5),"Neslaganje ograde projekcije");
        s.flags=(int)log.val("quality_mask") | (int)log.val("resolution_flag");
        if(s.flags!=0) { if(firstWarning<0) firstWarning=k; flagged++; }
        append(s);
    }

    void append(Sample s) throws IOException {
        int k=samples.size();
        double dt=k==0?0:s.t-last().t;
        if(k>0) {
            Sample a=first(),prev=last();
            s.i=1.5*Math.log(a.u/s.u)+.5*Math.log(a.d/s.d);
            double diff=s.i-prev.i;
            s.rate=diff/dt;
            require(Double.isFinite(s.rate),"Neodređena stopa");
            // Signed zero stays in the ledger. Only group adjacent observed signs.
            s.direction=diff>0?1:diff<0?-1:0;
            positive+=Math.max(0,diff); negative+=Math.max(0,-diff);
            if(s.direction==0) zeros++;
            if(s.direction!=0) {
                if(episodes.isEmpty() || episodes.get(episodes.size()-1).sign!=s.direction) {
                    episodes.add(new Episode(k-1,k,s.direction));
                } else episodes.get(episodes.size()-1).end=k;
            }
            if(s.i<samples.get(worst).i) worst=k;
            if(prev.i<0 && s.i>=0 && Double.isNaN(firstRepayment)) firstRepayment=s.t;
            while(s.z>=Math.scalb(a.z,hits.size()+1)) {
                require(hits.size()<100,"Previše pragova");
                hits.add(k);
            }
            energyError+=(s.u-prev.u)+nu*dt*(s.z+prev.z);
        }
        samples.add(s);
    }

    void fields(Files files) throws Exception {
        boolean fft=n<=96 && Runtime.getRuntime().maxMemory()-Runtime.getRuntime().totalMemory()
                +Runtime.getRuntime().freeMemory()>32L*n*n*n+16000000L;
        Spectrum calc=new Spectrum(n);
        boolean tangent=fft && n<=64 && Runtime.getRuntime().maxMemory()-Runtime.getRuntime().totalMemory()
                +Runtime.getRuntime().freeMemory()>150L*n*n*n+24000000L;
        Map<Integer,String> digests=new HashMap<>();
        try(Csv fields=new Csv(files.open("lab/record_fields.csv"))) {
            while(fields.next()) {
                require(++fieldCount<=512,"Previše zapisa polja");
                String role=fields.text("role");
                int k=Integer.parseInt(fields.text("k")),level=Integer.parseInt(fields.text("level"));
                int count=Integer.parseInt(fields.text("components"));
                String file=fields.text("file");
                boolean valid=role.equals("initial") && level==0 && k==0;
                if(level>0 && level<=hits.size()) {
                    int offset=k-hits.get(level-1);
                    valid=(role.equals("hit") && offset==0) || (role.equals("left") && offset==-1)
                            || (role.equals("post") && offset==1);
                }
                require(valid && k>=0 && k<samples.size()
                      && file.equals("field_r"+level+"_"+role+".f32")
                      && (count==4 || count==3) && fields.val("bytes")==4*count*n*n*n
                      && fields.text("status").equals("ok") && fields.val("t")==samples.get(k).t
                      && Math.abs(fields.val("Z")-samples.get(k).z)<1.e-6*samples.get(k).z,
                      "Neispravan zapis polja");
                boolean fresh=!digests.containsKey(k);
                Spectrum.Result r=calc.measure(files.open("lab/"+file),fields.text("sha256"),count,
                                               fresh && fft,fresh && tangent);
                if(!fresh) {
                    require(r.velocitySha.equals(digests.get(k)),"Dva različita polja na istom koraku");
                    continue;
                }
                digests.put(k,r.velocitySha);
                Sample s=samples.get(k);
                if(k==0) sha=r.velocitySha;
                s.c=r.c; s.qFFT=r.q;
                if(fft) require(s.c>=s.lo-1e-5*s.hi && s.c<=s.hi*(1+1e-5),"C iz polja izvan raspona");
                if(tangent) {
                    Tangent tan=new Tangent(calc,nu);
                    tan.evaluate(r.raw);
                    s.gamma=tan.gamma; s.perp=tan.perp; s.rank=tan.rank;
                    s.shift=1-tan.dr/tan.d;
                    s.dRatio=tan.d/s.d-1;
                }
                saved.add(k);
            }
        }
        require(!sha.isEmpty(),"Nedostaje provjereno početno polje");
        Collections.sort(saved);
    }

    void summarize() {
        turns=Math.max(0,episodes.size()-1);
        for(int i=0;i+2<episodes.size();i++) {
            Episode e=episodes.get(i);
            if(e.sign<0) {
                cycles++;
                if(samples.get(episodes.get(i+1).end).i<samples.get(e.begin).i) negativeCycles++;
            }
        }
    }

    // Endpoint estimate at a full snapshot, two-sided moment estimate elsewhere.
    double envelope(Sample s,boolean upper) {
        if(s==first()) return 0;
        double l=ratio(first(),upper), r=ratio(s,!upper);
        return l>0 && r>0?s.i+.5*(Math.log(l)-Math.log(r)):Double.NaN;
    }
    double ratio(Sample s,boolean upper) {
        if(Double.isFinite(s.shift)) return 1-s.shift;
        if(upper) return 1;
        double bound=Double.isFinite(s.floor)?s.floor:nu*nu*s.z*s.z/s.u;
        return Math.min(1,bound/s.d);
    }

    String csv() {
        StringBuilder b=new StringBuilder("scope,velocity_sha256,N,scene,nu,k,t,U,Z,Y,A,Q,kappa,omega_max,dp_rms,Q4,Dlab,I_lab,Gamma_lab_mean,C_lo,C_hi,C_fft,W_fft,quality_or,mask_Q_compression_peak,falling_I,Gamma_lab_point,Gamma_perp_point,shift_fraction,Gram_rank,D_relative_error,Dperp_floor,I_perp_lo,I_perp_hi\n");
        for(int k=0;k<samples.size();k++) {
            Sample s=samples.get(k);
            b.append(replay?"MAC18_REPLAY_FP64,":"MAC18_NUMERICAL_ONLY,").append(sha).append(',').append(n).append(',').append(scene).append(',').append(nu).append(',').append(k);
            for(double v:new double[]{s.t,s.u,s.z,s.y,s.a,s.q,s.kappa,s.omega,s.pdot,s.q4,s.d,s.i,
                    k>0?s.rate:Double.NaN,s.lo,s.hi,s.c,s.w(s.c)}) {
                b.append(',');
                if(Double.isFinite(v)) b.append(v);
            }
            b.append(',').append(replay?"":Integer.toString(s.flags)).append(',').append(mask(k)).append(',')
             .append(s.direction<0?1:0);
            for(double value:new double[]{s.gamma,s.perp,s.shift,s.rank>=0?s.rank:Double.NaN,s.dRatio,s.floor,envelope(s,false),envelope(s,true)}){
                b.append(',');
                if(Double.isFinite(value)) b.append(value);
            }
            b.append('\n');
        }
        return b.toString();
    }

    // Observed endpoint changes only. These are not continuum sign labels.
    int mask(int k) {
        if(k==0) return -1;
        Sample a=samples.get(k-1),b=samples.get(k);
        if(!Double.isFinite(a.omega+b.omega)) return -1;
        return (b.q>a.q?4:0) | (b.a*a.z>a.a*b.z?2:0) | (b.omega>a.omega?1:0);
    }

    // Only for the built-in, anonymized measurements produced by Check and the replay.
    static History demo(InputStream in) throws IOException {
        History h=new History();
        try(Csv csv=new Csv(in)) {
            while(csv.next()) {
                int k=h.samples.size();
                if(k==0) {
                    h.replay="MAC18_REPLAY_FP64".equals(csv.text("scope"));
                    h.scene=(int)csv.val("scene"); h.nu=csv.val("nu");
                    h.n=(int)csv.val("N"); h.sha=csv.text("velocity_sha256");
                }
                Sample s=new Sample();
                s.t=csv.val("t"); s.u=csv.val("U"); s.z=csv.val("Z"); s.y=csv.val("Y");
                s.a=csv.val("A"); s.kappa=csv.val("kappa"); s.q=csv.val("Q");
                s.omega=csv.text("omega_max").isEmpty()?Double.NaN:csv.val("omega_max");
                s.pdot=csv.text("dp_rms").isEmpty()?Double.NaN:csv.val("dp_rms");
                s.q4=csv.text("Q4").isEmpty()?Double.NaN:csv.val("Q4"); s.d=csv.val("Dlab"); s.i=csv.val("I_lab");
                if(csv.keys.containsKey("Dperp_floor") && !csv.text("Dperp_floor").isEmpty())
                    s.floor=csv.val("Dperp_floor");
                s.lo=csv.val("C_lo"); s.hi=csv.val("C_hi"); s.flags=h.replay?0:(int)csv.val("quality_or");
                if(s.flags!=0){if(h.firstWarning<0) h.firstWarning=k; h.flagged++;}
                if(!csv.text("C_fft").isEmpty()) {
                    s.c=csv.val("C_fft");
                    s.qFFT=s.c*s.c/(1-csv.val("W_fft")/s.c);
                    if(!csv.text("Gamma_perp_point").isEmpty()){
                        s.gamma=csv.val("Gamma_lab_point");s.perp=csv.val("Gamma_perp_point");
                        s.shift=csv.val("shift_fraction");s.rank=(int)csv.val("Gram_rank");
                        if(!csv.text("D_relative_error").isEmpty()) s.dRatio=csv.val("D_relative_error");
                    }
                    h.saved.add(k);
                }
                h.append(s);
            }
        }
        h.summarize();
        return h;
    }
}
