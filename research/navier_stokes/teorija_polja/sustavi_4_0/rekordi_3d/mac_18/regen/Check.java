package hr.drnas.regen;
import java.io.*;
import java.util.*;

public final class Check {
    public static void main(String[] args) throws Exception {
        for(int n:new int[]{16,32,48,64,96}) {
            double[] data=new double[n*n*n];
            for(int i=0;i<data.length;i++) data[i]=Math.sin(2*Math.PI*(i%n+2*(i/n%n)+3*(i/n/n))/n);
            double c=new Spectrum(n).critical(data,new double[data.length]);
            double s=0;
            for(int k=1;k<=3;k++) s+=Math.pow(Math.sin(Math.PI*k/n),2);
            if(Math.abs(c-.5*n*Math.sqrt(s)/Math.PI)>1e-10) throw new AssertionError("FFT "+n);
        }
        for(int i=0;i<6;i++) {
            History h=History.demo(new FileInputStream("demo/"+i+".csv"));
            if(Math.abs(h.positive-h.negative-h.last().i)>1.e-12 || !h.csv().startsWith("scope")) throw new AssertionError();
            if(i==5 && !(h.first().perp<0 && h.first().gamma>0)) throw new AssertionError("frame mismatch");
            if(i<2 && (h.turns!=1 || h.hits.size()!=2 || h.firstWarning<0)) throw new AssertionError();
        }
        // Segment balance, a flat step, a complete loss and the unfinished last return.
        History events=new History();
        for(double I:new double[]{0,-.7,-.7,-.3,-.4}) {
            History.Sample s=new History.Sample();
            s.t=events.samples.size();s.d=Math.exp(-2*I);s.u=s.z=1;
            events.append(s);
        }
        events.summarize();
        if(events.cycles!=1 || events.negativeCycles!=1 || events.zeros!=1 || events.turns!=2)
            throw new AssertionError("cycle bookkeeping");
        for(String a:args) {
            if(a.endsWith(".bad")) {
                try {History.zip(new File(a)); throw new AssertionError("malformed file accepted");}
                catch(IOException expected) { continue; }
            }
            if(a.endsWith(".field")) {
                try(DataInputStream in=new DataInputStream(new BufferedInputStream(new FileInputStream(a)))) {
                    int n=in.readInt();double nu=in.readDouble();
                    double[][] u=new double[3][n*n*n];
                    for(double[] row:u)for(int i=0;i<row.length;i++) row[i]=in.readDouble();
                    Tangent t=new Tangent(new Spectrum(n),nu);
                    t.evaluate(u);
                    try(PrintWriter out=new PrintWriter(a+".txt")) {
                        out.println(t.gamma+" "+t.perp+" "+t.rank+" "+t.d+" "+t.dr+" "+t.energy+" "+t.orth);
                    }
                }
                continue;
            }
            if(a.endsWith(".local")) {
                History h=History.local(new File(a));
                System.out.println("Local "+h.sha+" "+h.last().i);
                continue;
            }
            History h=History.zip(new File(a));
            System.out.printf(Locale.ROOT,"%d %s %d %d %.10f %.8f %.8f %d%n",h.n,h.sha,h.samples.size(),
                    h.turns,h.last().i,h.first().c,h.last().hi,h.flagged);
            try(PrintWriter out=new PrintWriter(a+".csv")) { out.print(h.csv()); }
        }
    }
}
