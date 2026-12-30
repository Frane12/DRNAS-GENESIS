package hr.drnas.regen;

import android.app.*;
import android.content.*;
import android.graphics.*;
import android.graphics.drawable.GradientDrawable;
import android.net.Uri;
import android.os.Bundle;
import android.view.*;
import android.widget.*;
import java.io.*;
import java.util.*;

public final class Dashboard extends Activity {
    static final int BASE=0xff07101d, CARD=0xff112134, TEXT=0xfff1f6fc, SUB=0xffaec2d8,
            MINT=0xff64e7d2, GOLD=0xffffc275, BLUE=0xff84bfff;
    static final int OPEN=17,SAVE=18;
    static final String[] titles={"64³  ·  Δt","64³  ·  Δt/2","Faza  +","Faza  −","Asimetrično u","Isto polje −u"};
    LinearLayout page;
    ScrollView scroll;
    History h, pinned;
    boolean loading;
    String pending;

    static int dp(Context c,int v){ return Math.round(v*c.getResources().getDisplayMetrics().density); }
    int d(int v){ return dp(this,v); }
    static GradientDrawable bg(Context c,int color) {
        GradientDrawable g=new GradientDrawable();g.setColor(color);g.setCornerRadius(dp(c,13));return g;
    }
    static TextView button(Context c,String label,boolean primary,View.OnClickListener action) {
        TextView v=new TextView(c);
        v.setText(label);v.setTextColor(primary?BASE:MINT);v.setTextSize(14);
        v.setTypeface(Typeface.DEFAULT_BOLD);v.setGravity(Gravity.CENTER);
        v.setPadding(dp(c,8),dp(c,10),dp(c,8),dp(c,10));v.setMinHeight(dp(c,46));
        v.setBackground(bg(c,primary?MINT:0xff183448));
        v.setOnClickListener(action); v.setFocusable(true);
        return v;
    }
    /** Called once from the Regularity Lab layout of the installed variant. */
    public static void attach(Activity a,LinearLayout lab) {
        TextView b=button(a,"Γ   ·   Povratci i klase    →",false,v->a.startActivity(new Intent(a,Dashboard.class)));
        LinearLayout.LayoutParams lp=new LinearLayout.LayoutParams(-1,-2);lp.bottomMargin=dp(a,10);
        lab.addView(b,lp);
    }
    static String f(double v) {
        if(!Double.isFinite(v)) return "—";
        return String.format(Locale.ROOT,Math.abs(v)<.0001 && v!=0?"%.3g":"%.6f",v).replace('.',',');
    }
    static String t(double v) { return String.format(Locale.ROOT,"%.4f",v).replace('.',','); }
    LinearLayout block() {
        LinearLayout a=new LinearLayout(this);
        a.setOrientation(LinearLayout.VERTICAL);a.setPadding(d(15),d(13),d(15),d(13));a.setBackground(bg(this,CARD));
        LinearLayout.LayoutParams p=new LinearLayout.LayoutParams(-1,-2);p.topMargin=d(13);page.addView(a,p);return a;
    }
    TextView text(LinearLayout v,String value,int size,int color,boolean bold) {
        TextView w=new TextView(this);
        w.setText(value);w.setTextColor(color);w.setTextSize(size);w.setLineSpacing(d(2),1);
        w.setPadding(0,d(4),0,d(4));if(bold)w.setTypeface(Typeface.DEFAULT_BOLD);
        v.addView(w);return w;
    }
    void line(LinearLayout v,String s){ text(v,s,14,SUB,false); }
    void title(LinearLayout v,String s){ text(v,s,16,TEXT,true); }
    void row(LinearLayout v,String a,Runnable ra,String b,Runnable rb,boolean primary) {
        LinearLayout r=new LinearLayout(this);
        r.setPadding(0,d(8),0,0);
        r.addView(button(this,a,primary,w->ra.run()),new LinearLayout.LayoutParams(0,-2,1));
        LinearLayout.LayoutParams p=new LinearLayout.LayoutParams(0,-2,1);p.leftMargin=d(8);
        r.addView(button(this,b,false,w->rb.run()),p);
        v.addView(r);
    }
    @Override public void onCreate(Bundle b) {
        super.onCreate(b);
        scroll=new ScrollView(this);scroll.setBackgroundColor(BASE);scroll.setFillViewport(true);
        page=new LinearLayout(this);page.setOrientation(LinearLayout.VERTICAL);page.setPadding(d(16),d(10),d(16),d(44));
        scroll.addView(page);setContentView(scroll);
        render();
    }

    interface Source { History load() throws Exception; }
    void read(String name,Source src) {
        if(loading) return;
        loading=true;render();
        new Thread(()->{
            try {
                History x=src.load();x.source=name;
                runOnUiThread(()->{ if(!isDestroyed()){loading=false;h=x;render();} });
            } catch(Exception|OutOfMemoryError ex) {
                runOnUiThread(()->{
                    if(isDestroyed()) return;
                    loading=false;render();
                    new AlertDialog.Builder(this).setTitle("Zapis nije prihvaćen")
                    .setMessage("Prethodni nalaz ostaje odvojen.\n"+ex.getMessage()).setPositiveButton("U redu",null).show();
                });
            }
        },"MAC18-observation").start();
    }
    void local(){
        File root=new File(getFilesDir(),"runs");
        File[] files=root.listFiles(x->x.isFile() && new File(x.getParent(),x.getName()+".lab/feedback.csv").isFile());
        if(files==null || files.length==0){
            new AlertDialog.Builder(this).setTitle("Još nema snimljenih pokusa")
            .setMessage("U Regularity Labu pokreni Smicanje 3D ili NEMESIS ±. Za ostale 3D scene uključi puna polja i 7 pojaseva. Za staru instalaciju odaberi Puni ZIP.")
            .setPositiveButton("U redu",null).show();return;
        }
        Arrays.sort(files,(a,b)->Long.compare(b.lastModified(),a.lastModified()));
        String[] names=new String[files.length];
        for(int i=0;i<files.length;i++) names[i]=files[i].getName();
        new AlertDialog.Builder(this).setTitle("Lokalne serije · najnovija prva").setItems(names,
                (a,i)->read("Lokalno · "+names[i],()->History.local(files[i]))).show();
    }
    void open(){
        startActivityForResult(new Intent(Intent.ACTION_OPEN_DOCUMENT).addCategory(Intent.CATEGORY_OPENABLE)
                .setType("*/*"),OPEN);
    }
    void save(){
        pending=h.csv();
        startActivityForResult(new Intent(Intent.ACTION_CREATE_DOCUMENT).addCategory(Intent.CATEGORY_OPENABLE)
                .setType("text/csv").putExtra(Intent.EXTRA_TITLE,"DRNAS-saldo-"+h.sha.substring(0,10)+"-"+h.samples.size()+".csv"),SAVE);
    }
    void message(String s){Toast.makeText(this,s,Toast.LENGTH_LONG).show();}
    @Override protected void onActivityResult(int request,int result,Intent data){
        super.onActivityResult(request,result,data);
        if(result!=RESULT_OK || data==null || data.getData()==null){pending=null;return;}
        Uri uri=data.getData();
        if(request==SAVE && pending!=null) {
            String content=pending;pending=null;
            new Thread(()->{
                try(OutputStream out=getContentResolver().openOutputStream(uri,"wt")) {
                    out.write(content.getBytes("UTF-8"));out.flush();
                } catch(Exception e){runOnUiThread(()->message("Spremanje nije uspjelo."));return;}
                runOnUiThread(()->message("CSV je spremljen."));
            }).start();return;
        }
        if(request==OPEN) read("Uvezeni ZIP",()->{
            File copy=File.createTempFile("mac18",".zip",getCacheDir());
            try {
                try(InputStream in=getContentResolver().openInputStream(uri); OutputStream out=new FileOutputStream(copy)){
                    byte[] buf=new byte[65536];int k;long total=0;
                    while((k=in.read(buf))>=0) {
                        History.require((total+=k)<=1073741824L,"ZIP veći od 1 GiB");
                        out.write(buf,0,k);
                    }
                }
                return History.zip(copy);
            } finally {copy.delete();}
        });
    }
    void demo(int i) {
        read((i<2?"Mobilni zapis · ":"FP64 ponavljanje · ")+titles[i],
                ()->History.demo(getAssets().open("regen/"+i+".csv")));
    }
    void render() {
        page.removeAllViews();
        text(page,"‹   REGULARITY LAB     /     1.9",13,MINT,true).setOnClickListener(v->finish());
        text(page,"Povratci i klase",26,TEXT,true);
        if(loading){page.addView(new ProgressBar(this));line(page,"Čitam seriju i provjeravam polja…");return;}
        row(page,"Moje serije",this::local,"Otvori puni ZIP",this::open,true);
        if(h==null) {
            LinearLayout a=block();
            title(a,"Gdje se rast doista obnavlja?");
            line(a,"Odaberi dovršen pokus ili pauziraj simulaciju. Svaki izračun kreće od prvog uzorka. Usporedi promjenu smjera s ukupnim saldom i rastom kritične veličine C.");
            line(a,"Za postojeći Fluid 1.8 odaberi Puni ZIP. Obrada se odvija na uređaju.");
        } else show();
        LinearLayout a=block();
        title(a,"Šest pokusnih zapisa");
        line(a,"Ista početna brzina na dvije vremenske mreže. Zatim provjeri dva različita početna fazna odnosa na 32³.");
        row(a,titles[0],()->demo(0),titles[1],()->demo(1),false);
        row(a,titles[2],()->demo(2),titles[3],()->demo(3),false);
        line(a,"Na 24³ polja u i −u imaju jednake početne U, Z i C. Usporedi oba predznaka Γ pod Smjer promjene.");
        row(a,titles[4],()->demo(4),titles[5],()->demo(5),false);
        a=block();title(a,"Kako čitati rezultate");
        line(a,"I = ½ log[(U₀³ D₀)/(U³ D)]. D je kvadrat norme brzine promjene polja u mrežnom sustavu. Pad I znači negativnu srednju Γ u tom koraku. Graf koristi laboratorijsku Γ. Na punim snimkama do 64³ uspoređujemo je s trenutačnom Γ nakon uklanjanja zajedničkog pomaka pomoću ortogonalne projekcije. Crtica označava nedostupan podatak.");
        line(a,"Raspon salda nakon projekcije koristimo kad nedostaje puna snimka. Računamo ga iz energije, prijenosa po pojasevima i promjene Z. Zaokruživanje može pomaknuti granice. Procjene nisu certificirane.");
        line(a,"C koristi korijen MAC Laplaciana. Na snimkama početka i oko rekorda do 96³, ako memorija dopušta, računamo ga FFT-om iz polja. Ostale vrijednosti ograničene su pomoću sedam pojaseva. Prazan stupac znači da mjerenja nema.");
        line(a,"Δt kontrole traže jednak otisak početne brzine, mrežu, ν i isti horizont. Masku u CSV-u čine porasti Q (4), √(A/Z) (2) i vrha vrtložnosti (1) između uzoraka. −1 znači neodređeno.");
        text(a,"Periodički MAC · numerički tragovi\nGlobalna regularnost ostaje otvorena.",14,GOLD,true);
        scroll.post(()->scroll.scrollTo(0,0));
    }
    void show(){
        History.Sample a=h.first(), z=h.last();
        LinearLayout box=block();
        text(box,h.source,13,MINT,true);
        title(box,h.n+"³  ·  "+(h.scene<0?"kontrola":"scena "+h.scene)+"  ·  ν "+f(h.nu));
        line(box,(h.samples.size()-1)+" koraka  ·  t = "+t(z.t)+"  ·  "+h.sha.substring(0,12));
        text(box,(z.i<0?"Negativan saldo":"Saldo od početka")+"   "+f(z.i),20,z.i<0?GOLD:TEXT,true);
        double lower=h.envelope(z,false),upper=h.envelope(z,true),minimum=0;
        for(History.Sample s:h.samples) minimum=Math.min(minimum,h.envelope(s,false));
        line(box,"Saldo nakon projekcije pomaka   "+f(lower)+(lower==upper?"":" do "+f(upper)));
        line(box,"Donja procjena na svim uzorcima   "+f(minimum));
        box.addView(new Trace(this,h),new LinearLayout.LayoutParams(-1,d(120)));
        line(box,"Najniže "+f(h.samples.get(h.worst).i)+" pri t = "+t(h.samples.get(h.worst).t));
        line(box,"Padovi −"+f(h.negative)+"    Oporavci +"+f(h.positive));
        line(box,"Obrati "+h.turns+"   ·   Puni ciklusi "+h.cycles+"   ·   Od toga s gubitkom "+h.negativeCycles);
        if(Double.isFinite(h.firstRepayment)) line(box,"Prvi uzorak s nadoknadom ukupnog gubitka pri t = "+t(h.firstRepayment));
        if(h.flagged>0) text(box,"Oprez · "+h.flagged+" označenih uzoraka. Prvo upozorenje pri t = "+t(h.samples.get(h.firstWarning).t),14,GOLD,true);
        else line(box,h.replay?"Izvorne maske nisu dostupne.":"Bez oznake upozorenja u zapisu.");
        row(page,pinned==h?"Otpusti kontrolu":"Veži za usporedbu",()->{pinned=pinned==h?null:h;render();},"Spremi CSV",this::save,false);
        if(pinned!=null && pinned!=h) {
            LinearLayout q=block(); title(q,"Usporedba s vezanom serijom");
            line(q,pinned.source+"  ·  "+(pinned.samples.size()-1)+" koraka");
            boolean same=pinned.sha.equals(h.sha) && pinned.n==h.n && pinned.nu==h.nu && Math.abs(pinned.last().t-z.t)<1e-10;
            text(q,same?"Ista početna brzina, ν i horizont":"Različiti podaci ili horizont",14,same?MINT:GOLD,true);
            line(q,"Saldo   "+f(pinned.last().i)+"  →  "+f(z.i)+"\nZ/Z₀   "+f(pinned.last().z/pinned.first().z)+"  →  "+f(z.z/a.z));
            if(same) line(q,"Razlika salda   "+f(z.i-pinned.last().i));
            else line(q,"Usporedba klasa. Ne tumači razliku kao pogrešku koraka.");
        }
        box=block();title(box,"Rekordi i kritična veličina");
        text(box,"Z/Z₀   "+f(z.z/a.z)+"   ·   "+h.hits.size()+" udvostručenja Z",15,BLUE,true);
        double initialLo=Double.isFinite(a.c)?a.c:a.lo,initialHi=Double.isFinite(a.c)?a.c:a.hi;
        double ml=0,mh=0;
        for(History.Sample s:h.samples){ml=Math.max(ml,Double.isFinite(s.c)?s.c:s.lo);mh=Math.max(mh,Double.isFinite(s.c)?s.c:s.hi);}
        line(box,"Vrh C/C₀ u uzorcima   "+f(ml/initialHi)+" – "+f(mh/initialLo));
        text(box,ml>2.0001*initialHi?"Dosegnuto 2C₀ u uzorcima":mh<1.9999*initialLo?"Bez dosega 2C₀ u uzorcima":"Doseg 2C₀ neodređen",14,MINT,true);
        History.Episode fall=null;
        for(History.Episode e:h.episodes) if(e.sign<0){fall=e;break;}
        if(fall!=null && !h.hits.isEmpty()) {
            double start=h.samples.get(fall.begin).t, stop=h.samples.get(fall.begin+1).t;
            line(box,"Prvi korak s padom I   "+t(start)+" – "+t(stop));
            for(int j=0;j<Math.min(4,h.hits.size());j++) {
                int k=h.hits.get(j);
                double l=start-h.samples.get(k).t, r=stop-h.samples.get(k-1).t;
                line(box,"Razmak prema Z × "+(1<<(j+1))+"   "+t(l)+" do "+t(r)
                    +(l>0?"  ·  pad poslije":r<0?"  ·  pad prije":"  ·  redoslijed neodređen"));
            }
            line(box,"Razmaci uspoređuju snimljene korake. Upozorenja i dalje vrijede.");
        }
        int shown=0;
        for(int k:h.saved) {
            History.Sample s=h.samples.get(k);
            if(++shown>7 && k!=h.saved.get(h.saved.size()-1)) continue;
            line(box,"k "+k+"   ·   t "+t(s.t)+"   ·   Z/Z₀ "+t(s.z/a.z)+"\nC "+f(s.c)+"   ·   W "+f(s.w(s.c)));
        }
        box=block();
        title(box,"Smjer promjene na snimkama");
        line(box,"Prva vrijednost je Γ u mreži, druga nakon projekcije pomaka. To su trenutačne stope. Saldo ostaje u mrežnom sustavu.");
        int nMeasured=0;
        for(int k:h.saved) {
            History.Sample s=h.samples.get(k);
            if(!Double.isFinite(s.perp)) continue;
            nMeasured++;
            boolean diff=s.gamma*s.perp<0 && Math.min(Math.abs(s.gamma),Math.abs(s.perp))>1.e-5;
            if(nMeasured<=7 || diff) {
                text(box,"t "+t(s.t)+"   ·   "+f(s.gamma)+"   /   "+f(s.perp),14,diff?GOLD:TEXT,true);
                line(box,"Saldo nakon projekcije   "+f(h.envelope(s,false))+
                          (h.envelope(s,false)==h.envelope(s,true)?"":" do "+f(h.envelope(s,true))));
                if(diff) line(box,"Suprotni predznaci. Ponovi s manjim korakom i gušćom mrežom.");
                if(Math.abs(s.dRatio)>1e-4) line(box,"Oprez · D iz polja odstupa od zapisa.");
            }
        }
        if(nMeasured==0) line(box,"Za ove snimke nema dovoljno memorije ili mreža prelazi 64³.");
        if(nMeasured>7) line(box,"Sve vrijednosti dostupne su u CSV-u.");
        box=block();title(box,"Početni odziv i zajednički rast");
        line(box,"Početni Y   "+f(a.y)+"   ·   Q₄   "+f(a.q4)+"\nPočetni RMS promjene tlaka   "+f(a.pdot));
        int both=0,clean=0,active=0;
        double duration=0;
        for(int i=1;i<h.samples.size();i++) {
            if(h.mask(i)!=7) continue;
            active++;
            History.Sample now=h.samples.get(i),before=h.samples.get(i-1);
            if(now.direction<0) {
                both++; duration+=now.t-before.t;
                if((now.flags|before.flags)==0) clean++;
            }
        }
        if(h.mask(1)>=0) {
            line(box,"Zajednički porast Q, kompresije i vrha u "+active+" koraka. Uz pad salda u "+both+" koraka, od toga "+clean+" bez upozorenja na oba ruba.");
            line(box,"Zbroj trajanja tih "+both+" koraka   "+t(duration));
        } else line(box,"Vrh vrtložnosti nije zabilježen za ovu usporedbu.");
        line(box,"Zadnji Q   "+f(z.q)+"    κ   "+f(z.kappa)+"\nOstatak bilance U   "+f(h.energyError));
        box=block();title(box,"Povijest od prvog koraka");
        int count=h.episodes.size();
        for(int j=0;j<Math.min(count,24);j++){
            History.Episode e=h.episodes.get(j); History.Sample l=h.samples.get(e.begin),r=h.samples.get(e.end);
            text(box,(e.sign<0?"Pad":"Oporavak")+"   "+t(l.t)+" – "+t(r.t)+(j==count-1?"   ·   otvoreno":""),14,e.sign<0?GOLD:MINT,true);
            line(box,"Promjena "+f(r.i-l.i)+"   ·   saldo "+f(r.i));
        }
        if(count>24) line(box,"Ostali intervali dostupni su u CSV-u.");
        line(box,"Nultih koraka "+h.zeros+". Prijelazi unutar koraka mogu ostati neopaženi.");
    }

    static final class Trace extends View {
        final History h;
        final Paint p=new Paint(Paint.ANTI_ALIAS_FLAG);
        Trace(Activity c,History data){super(c);h=data;setContentDescription("Saldo I od početka do zadnjeg uzorka");}
        @Override public void onDraw(Canvas c) {
            float w=getWidth()-8,b=getHeight()-22;
            double lo=0,hi=0;
            for(History.Sample s:h.samples){lo=Math.min(lo,s.i);hi=Math.max(hi,s.i);}
            double scale=b/Math.max(1.e-20,hi-lo);
            float zero=10+(float)(hi*scale);
            p.setColor(0xff62829c);p.setStrokeWidth(2);c.drawLine(4,zero,w+4,zero,p);
            float x=4,y=zero;p.setStrokeWidth(dp(getContext(),2));p.setStrokeCap(Paint.Cap.ROUND);
            for(History.Sample s:h.samples){
                float xx=4+(float)(w*s.t/h.last().t), yy=zero-(float)(s.i*scale);
                p.setColor(s.direction<0?GOLD:MINT);c.drawLine(x,y,xx,yy,p);x=xx;y=yy;
            }
        }
    }
}
