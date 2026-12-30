package hr.drnas.regen;

import android.util.DisplayMetrics;
import android.view.View;
import android.view.ViewGroup;
import android.widget.LinearLayout;
import android.widget.TextView;
import java.io.FileInputStream;
import org.junit.Test;
import org.junit.runner.RunWith;
import org.robolectric.Robolectric;
import org.robolectric.RobolectricTestRunner;
import org.robolectric.annotation.Config;
import static org.junit.Assert.*;

@RunWith(RobolectricTestRunner.class)
@Config(sdk=30,manifest=Config.NONE,qualifiers="hr-port-xxhdpi")
public class DashboardTest {
    private static String text(View v) {
        StringBuilder s=new StringBuilder();
        if(v instanceof TextView) s.append(((TextView)v).getText()).append("\n");
        if(v instanceof ViewGroup){
            ViewGroup g=(ViewGroup)v;
            for(int i=0;i<g.getChildCount();i++)s.append(text(g.getChildAt(i)));
        }
        return s.toString();
    }

    @Test public void showsAllCasesWithoutChangingHistory() throws Exception {
        Dashboard d=Robolectric.buildActivity(Dashboard.class).setup().get();
        LinearLayout lab=new LinearLayout(d);
        Dashboard.attach(d,lab);
        assertEquals(1,lab.getChildCount());
        assertTrue(lab.getChildAt(0).isClickable());
        assertTrue(text(d.page).contains("Moje serije"));
        for(int i=0;i<6;i++) {
            d.h=History.demo(new FileInputStream("demo/"+i+".csv"));
            d.h.source=Dashboard.titles[i];
            double endpoint=d.h.last().i;
            d.render();
            DisplayMetrics m=d.getResources().getDisplayMetrics();
            d.scroll.measure(View.MeasureSpec.makeMeasureSpec(m.widthPixels,View.MeasureSpec.EXACTLY),
                             View.MeasureSpec.makeMeasureSpec(m.heightPixels,View.MeasureSpec.EXACTLY));
            d.scroll.layout(0,0,m.widthPixels,m.heightPixels);
            String layout=text(d.page);
            assertTrue(layout.contains("Rekordi i kritična veličina"));
            assertTrue(layout.contains("Bez dosega 2C₀"));
            if(i==0){assertTrue(layout.contains("2 udvostručenja Z"));d.pinned=d.h;}
            if(i==1)assertTrue(layout.contains("Ista početna brzina"));
            if(i<2) {
                assertTrue(layout.contains("pad poslije"));
                assertTrue(layout.contains("pad prije"));
            }
            assertTrue(layout.contains("Saldo nakon projekcije pomaka"));
            for(History.Sample sample:d.h.samples) {
                double lo=d.h.envelope(sample,false),hi=d.h.envelope(sample,true);
                assertTrue(Double.isFinite(lo+hi) && lo<=hi+1e-12);
            }
            if(i>=2)assertTrue(layout.contains("Različiti podaci"));
            if(i==5)assertTrue(layout.contains("Suprotni predznaci"));
            assertEquals(endpoint,d.h.last().i,0);
        }
    }
}
