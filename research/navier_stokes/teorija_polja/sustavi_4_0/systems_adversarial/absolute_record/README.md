# NEMESIS — apsolutni rekord, kasni prijenos i stvarni deficit

**NUMERIČKI · REFINE_REQUIRED · GLOBAL REGULARITY OPEN**

[Analitički izvod na R³](../MIDDLE_CORE_ABSOLUTE_RECORD_SOURCE_AUDIT.md) · [Plan prije kontrolnih pokretanja](PLAN.md) · [Svi saldi](balances.json) · [Kontrole i FAIL](controls.csv) · [Ulazni SHA-256](inputs.json)

![Ukupni rekord, zaustavljanje rasta i promjena udjela zone B](diagnostic.png)

**Glavni nalaz.** Na punim kasnim arhivskim čvorovima ukupni $Z$ je niži čak i od početnog $Z_0$. U zasebnim kontrolama od početka ukupni se rekord zadnji put pomakne oko $t=8{,}7$. Kasniji porast visokog pojasa jest stvaran porast njegove apsolutne pohrane. Nema novog ukupnog rekorda u kasnim koracima nijedne od šest kontrolnih putanja. U bilanci primatelja B jedan dio dolazi od širenja njegovog udjela. Drugi dolazi od promjene ukupne visoke pohrane.

## 1. Što se može očitati iz arhive

Upotrijebljeni su [arhivski tenzori i kanali](../spatial_zone_replay/) iz periodičkog Taylor–Greenova pokusa s $\nu=0{,}002$ i punom MAC projekcijom. Niski pojas L ima $|k|<4$, srednji M ima $4\le|k|<16$, visoki H ima $|k|\ge16$. Kasni prozor traje od 35,0953855 do 38,9353855. Stara zona A je početna materijalna oznaka kasnog prozora, a B njezina okolina. U svim tablicama predznaci su potpisani. $D$ je pozitivna veličina gubitka. Decimalne točke služe usporedbi s datotekama.

Potpune matrice daju 3, 17 i 3 čvora redom. Zbrojeni su svi članovi, uključujući križne primatelje, ponovnu projekciju lokalizirane sile, tlak unutar sile, pomak oznake i viskoznost. Uslijed ortogonalnosti križni primatelji nestaju tek u globalnom zbroju. Najveći pohranjeni relativni rezidual projekcije sile bio je $1.16\,10^{-12}$ ili manje. Za sve pune čvorove vrijedi $Y=Z'<0$. Diskretni početni $Z_0=(3/8)\operatorname{sinc}(1/N)^2$ s $\operatorname{sinc}(x)=\sin(\pi x)/(\pi x)$ je veći od 0.3748. Prethodna maksimalna vrijednost nije potrebna za provjeru da u tim čvorovima nema napretka rekorda.

|Mreža|maks. Z u punim čvorovima|broj $Y<0$|izravni ΔZ|trapez L|trapez M|trapez H|zbroj trapeza minus ΔZ|
|---|---:|---:|---:|---:|---:|---:|---:|
|96³|.100034|3/3|−.017113|−.006515|−.011826|+.001032|−.000196|
|128³|.097185|17/17|−.019752|−.004762|−.015263|+.000270|−.000004|
|160³|.091342|3/3|−.018191|−.004624|−.014109|+.000278|−.000263|

Tri čvora daju grubu kvadraturu. Na 160³ odstupanje ukupne bilance blizu je iznosa procijenjenog visokog salda. Zato za pohranu H koristimo i gušće izravne razlike. Nismo interpolirali nepoznati rekord arhive, pripisali mu rekord kontrolne putanje ili isključili neopažene kontakte između čvorova.

### Preraspodjela i apsolutna promjena

Za gustu visoku arhivu neka su $H=H_A+H_B$, $b=H_B/H$. Na svakom paru čvorova vrijedi $\Delta H_B=\bar b\,\Delta H+\bar H\,\Delta b$ sa sredinama krajeva. Prostorni dio je točno suprotan za A. Ova podjela ne zahtijeva poznavanje ranog maksimuma. Iznosi u tablici množe se s $10^{-3}$, osim zadnja dva broja.

|Arhiva|ΔH|ΔA|ΔB|udio B u promjeni H|čista preraspodjela u B|lokalni rekordi H|padovi H|
|---|---:|---:|---:|---:|---:|---:|---:|
|96³ minmod|1.226659|.315173|.911486|.544060|.367427|64/64|0|
|128³ minmod|.270956|−.072844|.343800|.133314|.210486|29/64|17|
|128³ upwind|.270956|−.076719|.347675|.135694|.211981|58/128|34|
|160³ minmod|.448515|.110801|.337714|.207805|.129909|53/64|6|

Na 128³ minmod oko **61,22 %** prirasta B dolazi od promjene udjela, a 38,78 % od promjene visoke pohrane. Na 160³ prvi je udio oko 38,47 %. Znak ukupne promjene A mijenja se s mrežom. Lokalni rekord H ovdje počinje na lijevom rubu prozora, kao u [ranijem auditu](../MIDDLE_CORE_ABSOLUTE_GROWTH_RECORD_ZONE_HANDOFF.md). Rekord ukupnog $Z$ nije ponovno pokrenut.

**Koji član odlučuje?** Na 128³ minmod u B integrali iz A i B su $+.00185025$ i $+.00226161$, a viskozni je $-.00412759$. Taj međuzbroj je $-.00001572$. Oznaka doprinosi $+.00035955$, pa je prirast pozitivan. U A se oznaka pojavljuje sa suprotnim predznakom. Dio tlaka u kanalu B←A je $+.00016765$, B←B ima njegov negativ. Već su uključeni u dva kanala. Ovo pokazuje zašto iz jakog A→B unosa samog ne slijedi ni rast B bez pomaka oznake ni rast cijelog $Z$. Na 160³ je međuzbroj B prije oznake već pozitivan, oko $+.00013808$. Najveće apsolutno odstupanje integrala stope zone od izravne promjene je ispod $1.29\,10^{-7}$ na svim prikazanim gustim arhivama.

## 2. Kontrola od početka putanje

Iz [izvornog koda](../spatial_zone_replay/tg_stages.cpp) preuzeti su početno polje, rubni uvjeti simetrija, puni transport, viskoznost, tlačna projekcija, izvorni simbol Laplaceova operatora i SSPRK3. [Dodatak](measure.inc) mjeri stvarni $Z$ i projekciju u svakom koraku. Pojasevi se mjere na svaka četiri koraka do prozora i svaka dva poslije, pomoću DST-I za normalnu i DCT-II za tangentne osi. To je diskretna periodička shema. Nema prijenosa na kontinuirani spektar ili certificirane prostorne ograde.

Posebno je učitan izvorni [kasni presjek 96³](../../zajednicka_ograda/inputs/late_seed.zip) i ponovljeno svih 128 koraka. Maksimalna apsolutna odstupanja na 65 čvorova su $7.64\,10^{-17}$ za H i $1.46\,10^{-16}$ za njegovu stopu. Na tri puna čvora iznose $5.14\,10^{-16}$ za Z i $8.42\,10^{-17}$ za Y. Lokalni stupac R u toj zasebnoj datoteci počinje kasno i ne koristi se za ukupni rekord. Za 128³ i 160³ u ovim ulazima nema analognih ranih binarnih povijesti. Zato svih šest neovisnih pokusa koristi isti unaprijed odabrani vremenski raspored, bez spajanja s arhivskim poljima.

|Mreža, pola koraka|R zadnji|vrijeme vrha|razdoblja napretka R po indeksima koraka|maks. kasni Z|kasni ΔZ|kasni ΔH|
|---|---:|---:|---|---:|---:|---:|
|96³|2.743688|8.87133|(11,725], (827,910]|.100034|−.017113|+.00122664|
|128³|2.851300|8.76410|(11,899]|.097185|−.019752|+.00027096|
|160³|2.864977|8.67636|(11,890]|.091342|−.018191|+.00044851|

Na 96³ postoji stvarna obnova ukupnog rekorda nakon pada u toj diskretnoj povijesti. Nije stabilna pri prostornom zgusnuću. Broje se svi prirasti na mreži. To nije dokaz o broju ekstrema između koraka.

### Prijelaz kod vrha

Usporedimo dva uzastopna pojasna uzorka oko promjene $Y>0$ u $Y\le0$ najbliže globalnom maksimumu. U tablici su promjene **stope**, ne integrali. Širina intervala je približno 0.039. Redoslijed stupaca slijedi $\Delta Y=\sum_b(\Delta P_b-\Delta D_b)$.

|Mreža|vrijeme lijevo|ΔP L|−ΔD L|ΔP M|−ΔD M|ΔP H|−ΔD H|ΔY|
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|96³|8.85184|+.002418|+.000120|−.004576|−.002761|−.006085|−.029531|−.040415|
|128³|8.73485|+.002217|+.000124|−.007964|−.003177|−.013377|−.040543|−.062720|
|160³|8.65686|+.002047|+.000129|−.008001|−.003760|−.020164|−.031497|−.061245|

Najveća pojedinačna negativna promjena jest rast viskoznog gubitka H. Istodobno se smanjuje nelinearna proizvodnja H i M. U kasnom prozoru najveći neto minus ima M. Na 128³ su zaokruženi kontrolni kasni integrali $P_M=.042533$ i $D_M=.057794$, dok su $P_H=.010379$ i $D_H=.010108$. Uloge se odnose na članove jedne jednadžbe uz puni tlak, bez intervencije na operatoru.

### Provjera s rekordnom težinom

Za $\phi_k=1/[R_k(1+\rho_k)]$ izravni simetrični iznos je $\sum\bar\phi\,\Delta H$. Usporedba je s trapezom za $\phi(P_H-D_H)$ i, kod glatkog reza, dodatkom $\sum\overline{\phi\,\partial_K H}\,\Delta K$. Glatki rez je $K=4(R/Z_0)^{0.3}$, $m^2=x^2(3-2x)$ za $x=\mathrm{clip}(4|k|/K-3,0,1)$. Stupci A i B su zasebna egzaktna desna diskretna podjela (1) za H, sa zadržanim rubom. Njihov zbroj je $W_{\rm right}$, što se za konačne korake razlikuje od simetrične kvadrature.

|Mreža|A za H|B za H|simetrični W za H|ponderirani P za H|ponderirani D za H|ostatak H|pomični član glatkog reza|ostatak glatkog reza|
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|96³|.037352|.015233|.053773|1.371556|1.317786|+3.14e−6|−.117210|+5.25e−5|
|128³|.040111|.016123|.057454|1.419800|1.362345|−1.52e−6|−.118861|+4.89e−5|
|160³|.040581|.016331|.058126|1.456245|1.398117|−2.13e−6|−.118985|+5.21e−5|

Na 128³ stanice s porastom R daju izravno $+.139310$, ostale $-.081856$ za H. Ova podjela po vremenskim stanicama razlikuje se od A i B u (1). Ukupni logaritam na kraju je 1.108168. Visoki pojas u ovom konačnom pokusu drži samo manji dio pohrane na fronti. Omjer $W/L$ ovdje ne određuje univerzalni koeficijent.

## 3. Granice pouzdanosti i svi FAIL

- Kontrola $dt/2$ prolazi izabrane tolerancije za R i kasni ΔH na sve tri mreže. Najveća relativna promjena je 0,00453 % za R i 0,0744 % za kasni ΔH.
- **Šest prostornih FAIL** kroz dva rasporeda. Za pola koraka 96→128 mijenja R za 3,77 % i kasni ΔH za 352,70 %. Za 128→160 promjena R je 0,477 % i prolazi prag od 1 %, ali kasni ΔH mijenja se za 39,59 % i ne prolazi prag od 5 %. Relativna razlika računa se prema finijoj vrijednosti kao $|a-b|/|b|$. Predznak kasnog globalnog visokog prirasta je stabilan u prikazanim mjerenjima. Magnituda i predznak ΔA nisu pouzdano konvergirali.
- Na pola koraka najveći izmjereni udjeli disipacije iz $|k|\ge N/3$ iznose 30,31 %, 15,98 % i 7,53 %. To je razriješeni rep izračuna. Ne ograđuje odbačeni rep ni pogrešku prostorne diskretizacije.
- Na svih šest kontrola maksimalna RMS divergencija iznosi najviše $1.71\,10^{-13}$, apsolutni nelinearni kinetički rad $5.12\,10^{-15}$, najveći defekt podjele Z, P ili D $6.68\,10^{-13}$. Na pola koraka najveći apsolutni integralni defekti E i Z iznose $2.09\,10^{-7}$ i $1.37\,10^{-4}$. To su provjere mjerenih identiteta. Nemamo intervalni certifikat kontinuiranog NS reziduala ili trajanja kontakta s rekordom.

## 4. Reprodukcija

U ovoj mapi pokrenuti

~~~bash
python core_check.py
python audit.py
python figure.py
bash replay.sh
~~~

Prve dvije naredbe provjeravaju algebru i spremljene rezultate, treća crta prikaz, a zadnja nanovo gradi sve putanje u novom privremenom direktoriju. Skripta ispisuje maksimalne razlike prema izvornim CSV podacima, bez prepisivanja. Potrebni su Python 3, NumPy 2, SciPy, SymPy, Matplotlib, g++ s C++17 i libfftw3.so.3. Račun je napravljen uz NumPy 2.3.5 i SymPy 1.14. Za izmijenjene ulaze rezultati se svjesno obnavljaju naredbom `python audit.py --write`. Oznaka sub=1 znači 1800+128 koraka, sub=2 dvostruko više. Prazne ćelije u podacima su koraci bez mjerenja pojaseva, ne nule.
