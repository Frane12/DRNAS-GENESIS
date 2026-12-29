# Dvanaest vrtloga · trzaj kroz rast i dugo opadanje

[Graf](data/trzaj.png) · [Povrat u materijalnom računu](data/povrat.png) · [Rezovi ostatka](data/main_residual.csv.gz) · [Odabrani rezovi](data/cuts.csv) · [Sažetak](data/summary.json) · [Izvornih pet polja, MAC tangente](data/native_jet.csv) · [Fourierove tangente](data/tangent.csv) · [Kasni presjeci](data/tangent_tail.csv)

**Nalaz.** Na ovoj putanji najnegativniji doprinos trzaja zakrivljenosti enstrofije dolazi poslije njezina vrha. Mnogo kasnije njegov potpisani doprinos zakrivljenosti postaje pozitivan, dok se brzina promjene polja i dalje smanjuje i enstrofija pada. Zajednički povrat iz JF2 s pomakom praga iznosi oko 94,36 % vremenskog kvadrata. Najveći uzorkovani oporavak materijalnog zbroja s rubovima iznosi +0.002906 i završava već na t = 4.6872. Kasni prijelaz zbiva se nakon gašenja aktivne maske na svim pregledanim kasnim presjecima.

![Četiri pogleda na isti pokus](data/trzaj.png)

## Izvori i doseg provjere

Pregledan je [main bfbefdc6](https://github.com/Frane12/DRNAS-GENESIS/commit/bfbefdc69b53143340ebf28bfc7eec81794b80ab). [Izvorni ZIP zadt](https://github.com/Frane12/DRNAS-GENESIS/releases/download/zadt/DRNAS-1798051733318-64x3-1798051810949.zip) iz [mobilne usporedbe](../../evidence/NS-LOW-BAND-DEBIT01/morning-drnas/MOBILE-MIX-ENERGY-PANEL/README.md) potvrđuje scenu 2, 12 vrtloga, period $2\pi$, prostorne sredine, $64^3$, $\nu=0.004$, Vulkan FP32, 5579 koraka i završetak $315.2498707346$. Provjerena su oba SHA-256 iz [prepare.py](prepare.py). Početni k = 0 ima skalarne podatke. Puna polja postoje samo na k = 1, 7, 11, 21 i 5579. Stoga razlikujemo tri vrste podataka.

1. Izvornih 5580 redaka, uključujući $Y,\dot Y,P,D,\dot P,\dot D$ i članove tlaka. Iz samog $\dot Y$ ne može se očitati cijeli vektor $J$.
2. Zasebno ponavljanje od prvog polja do zadnjeg vremena bez ponovnog namještanja. MAC konačni volumeni, centrirani tokovi, eksplicitna difuzija, FFT Poissonova projekcija, SSPRK3, izvorni raspored koraka i FP64. Analitički se diferencira poludiskretna jednadžba u odabranim stanjima. Svaki je korak spremljen do 320, do 800 svaki četvrti, potom svaki 32. i završni. Kontrola s dva polukoraka na svakom izvornom koraku doseže k = 456. Kasna lokalna provjera počinje iz zasebno označenog kontrolnog polja.
3. Neovisna trenutna puna periodička 3DNS tangenta na kontinuirano solenoidalnom Fourierovu interpolantu pojedinog polja, po postupku iz [FIELD-PRED160](../predikcija_160/README.md). Ovdje nema neprekinute evolucije interpolanata punom PDE.

[Posljednji CORE audit](../../../ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment10/CORE_GEOMETRIC_COMMUTATOR_VECTOR_HARMONIC.md) i [provjera s tri presjeka](../activation_audit/phase_feedback/THREE_SNAPSHOT_SIGNED_CHECK.md) koriste hipoteze o rekordnim etapama. U ovom pokusu $X_{\max}=1.07050545$ i nema ni prvog udvostručenja. Ne primjenjujemo njihove pragove. Tamošnja oznaka J za kontrakciju tri presjeka razlikuje se od $u_{tt}$. Rezerva $3D_3/4$ ostaje netaknuta.

## 1. Što se može zaključiti iz samog izvornog zapisa

Koristimo pune norme $U=\|u\|_2^2$, $Z=\langle Lu,u\rangle$ i pozitivni $L=-\Delta_h$. Arhiva bilježi $U/2,Z/2$. Zbog toga je **$Y=Z'/2$**, $D=\nu\|Lu\|^2$, $Y=P-D$. Uz $v=u_t$, $J=u_{tt}$ definiramo
$$
 B_J=\langle Lu,J\rangle,\qquad Q_Z=\langle Lv,v\rangle,\qquad
 \dot Y=B_J+Q_Z=\dot P-\dot D.
$$
$Q_Z$ se razlikuje od vremenskog kvadrata iz JF1. U [history.csv.gz](data/history.csv.gz) su puni Z i izvorni Y. [sources.csv.gz](data/sources.csv.gz) čuva potpisane izvore i reziduale.

**Dodatna gornja provjera samo iz zapisa.** Za idealni poludiskretni operator neka su $a=D/\nu$, $r=\dot D/(2\nu)$, $m=(N\sin(\pi/N)/\pi)^2$, $M=3(N/\pi)^2$. Projekcija $L^{1/2}v$ na $L^{1/2}u$ i na okomiti ostatak $L^{3/2}u-(a/Z)L^{1/2}u$ daje
$$
 B_J\le \dot Y-\frac{Y^2}{Z}
 -\frac{(r-aY/Z)^2}{(M-a/Z)(a-mZ)}.
$$
Doista je kvadrat druge norme $\langle u,L^3 u\rangle-a^2/Z\le (M+m)a-mMZ-a^2/Z$ po $(M-\lambda)(\lambda-m)\ge0$ na nenultom spektru. Za degeneriran smjer zadržava se samo prvi razlomak. Na svim promatranim redcima nazivnik je pozitivan. Uz objavljene brojeve desna strana negativna je na 169 uzoraka. To je jednostrana dijagnostika, bez intervalne ograde FP32 pogreške.

| Događaj u izvornom zapisu | Vrijeme |
|---|---:|
| $Y$ prelazi u rast enstrofije | 0.235842 |
| Prvi prelazak $\dot Y$ iz plusa u minus | 0.669144 |
| Maksimum uzorkovanog Z, k = 71 | 1.166900 |
| $Y$ prelazi iz plusa u minus | 1.175287 |
| $\dot Y$ opet pozitivan | 2.064871 |
| Maksimum uzorkovanog $|\omega|$, k = 123 | 2.103728 |
| $\dot Y$ opet negativan | 3.949459 |
| Posljednji prelazak $\dot Y$ u plus | 5.186577 |

Nule su iz susjednih uzoraka linearnom interpolacijom. Nakon k = 71 svi spremljeni Y ostaju negativni. Od k = 42 do 71 integral $\dot P$ je +0.251758, a integral $-\dot D$ je −0.698105. Rast stope prestaje dok proizvodnja još raste. Na k = 284 do 800 integral $\dot P$ je −0.803040, a integral $-\dot D$ je +1.102807. Kasni oporavak Y prema nuli tada potječe od bržeg slabljenja disipacije. U svih 5580 redaka centrirani zapis $-\langle\omega^\top(\nabla^2 p)\omega\rangle$ je negativan. Razlike operatora $R_{\rm center}$ i $R_{\rm MAC}$ ostaju u bilanci. U k = 42 do 71 zajedno daju −0.434522.

## 2. Sam trzaj

Za MAC kvadratni tok $G_h$ i ortogonalni Leray $\mathbb P_h$ [kod](mac64.hpp) koristi
$$
 v=-\mathbb P_hG_h-\nu Lu,\qquad
 J=-\mathbb P_hDG_h[u]v-\nu Lv,\qquad
 \nabla_h p_t=-(I-\mathbb P_h)DG_h[u]v .
$$
Drugi potpisani test je $(\|v\|_2^2/2)'=\langle v,J\rangle$. U oba testa solenoidalni primatelj uklanja izravni gradijent $p_t$. Tlak ostaje u v unutar $DG_h[u]v$. U [tablici](data/main_jet.csv.gz) je $B_J$ pod imenom `LuJ`, a izravni viskozni doprinos je $-\nu\langle Lu,Lv\rangle=-\dot D/2$. Ostatak sadrži obje derivacije konvektivnog toka i implicitnu reakciju tlaka.

| k | t | $B_J$ | $Q_Z$ | $\dot Y$ |
|---:|---:|---:|---:|---:|
| 1 | 0.016604 | −9.79564 | +13.15736 | +3.36172 |
| 42 | 0.667606 | −17.4898 | +17.4974 | +0.00764 |
| 71 | 1.166900 | −22.6934 | +21.4073 | −1.28610 |
| 80 | 1.330367 | **−22.9186** | +21.8275 | −1.09108 |
| 87 | 1.455635 | −22.8056 | **+21.9246** | −0.88101 |
| 123 | 2.103728 | −18.3376 | +18.3810 | +0.04336 |
| 284 | 5.188642 | −4.27819 | +4.27840 | +0.000214 |
| 800 | 28.509871 | −0.002562 | +0.003106 | +0.000545 |

Najveća norma J među pregledanim stanjima je 2.05138 na prvom polju. Na svih 590 uzoraka ⟨v,J⟩ je negativan. Najnegativniji $B_J$ je na k = 80, oko 0.155 nakon silazne nule Y. Kontrola s polukorakom daje −22.9273 na istom k, pa +21.9333 za maksimum $Q_Z$ na istom k = 87. Nijedan od ovih ekstrema nema certifikat između uzoraka.

**Kasni prijelaz.** Na k = 3840 do 3872 ponovno smo izračunali svaki korak iz spremljenog početka tog dijela. Na njegovu kraju izvorni korak reproducira brzinu bez mjerljive razlike u FP64. [Korak](data/focus1.csv) i [lokalni polukorak](data/focus2.csv) oba daju promjenu predznaka između k = 3861 i 3862. Linearna procjena je $t=212.19952$ u oba računa. S obližnjih čvorova razmaknutih 32 koraka bila bi 212.21479. Lokalni polukorak kontrolira samo taj interval. Na završnom **izvornom** polju $B_J=+3.74068\cdot10^{-9}$, $Q_Z=+6.42969\cdot10^{-9}$, $Y=-9.60349\cdot10^{-7}$, $\langle v,J\rangle=-2.71957\cdot10^{-11}$. Izravna viskoznost u $B_J$ iznosi $+7.23204\cdot10^{-9}$, preostali dio $-3.49135\cdot10^{-9}$. Pozitivna zakrivljenost u repu spojiva je s daljnjim opadanjem enstrofije i norme v.

## 3. Koliko se vremenskog kvadrata ponovno napuni

Pratimo [JF1–JF2](../../../ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment10/extreme_regeneration/doubling_cut/JERK_FEEDBACK.md) i [R1–R5](../../../ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment10/extreme_regeneration/doubling_cut/jerk/RECHARGE.md) uz **diskretni test**. Potreban je zajednički položaj komponenata. Uzimamo $G=C G_h$, gdje C prosječi dvije nasuprotne plohe u središte ćelije. Uzimamo $b=\sqrt{\langle|G(t_1)|^2\rangle}=1.41478467$ iz prvog dostupnog polja i $c_1=c_2=b/4$. Ovo je izbor za ovaj test. Prag F i $w$ prate izvorne konvencije uz $U_0,Z_0$ iz k = 0, $M=\max(Z_0,\max_{i\le k} Z_i)$ iz svakog nativnog koraka i $M'=2Y$ samo pri rastućem kontaktu. Prvi doprinos počinje na $t_1=0.01660436$, pa je $W(t)=\int_{t_1}^t w$. Nema nadomještanja nedostajućeg polja na k = 0.

Za $g=|G|$, $e=G/g$, $l=\log_+((g+b)/(F+b))$ i $\phi=el$ postavimo $A=\langle G_t,\phi\rangle$, $h=\langle(g-F)_+\rangle/(F+b)$. Diferenciranje stvarnog toka daje $G_t=C DG_h[u]v$, $G_{tt}=C DG_h[u]J+2C G_h(v)$. Zato su stupci u [tablici](data/main_jet.csv.gz)
$$
 A_j=-\langle C DG_h[u]J,\phi\rangle,\quad C_2=-2\langle C G_h(v),\phi\rangle,
 \qquad A'=-A_j-C_2+Q_r+Q_a-M_{\rm time}.
$$
Uz oznake kvadrata i migracije iz JF1 na pragu F, $E=\langle(g+b)l-(g-F)_+\rangle$ i $E'=A-F'h$. U [svim prefiksima](data/main_prefixes.csv.gz) provjeravamo
$$
 \begin{aligned}
 \mathcal P&=[WA]_{t_1}^T+\int_{t_1}^T W(A_j+C_2+M_{\rm time})\,dt-\int_{t_1}^T w F'h\,dt,\\
 \mathcal Q&=\int_{t_1}^T W(Q_r+Q_a)\,dt,\\
 \mathcal P-\mathcal Q&=\int_{t_1}^T w(A-F'h)\,dt=[wE]_{t_1}^T-\int_{t_1}^T E\,dw .
 \end{aligned}
$$
Na prvom polju $Z<M$, pa $w(E_F-E_{\bar F})(t_1)=0.000264878$. Usporedba s višim pragom zato uključuje **oba** ruba razlike. Najveći uzorkovani iznos razlike je +0.00161017 na k = 13. Najveći apsolutni rub $WA$ je −0.0355302 na k = 54. Na kraju je taj rub nula. R5 je zasebna provjera trapezima po prirastima $F'$, uključujući promjenu grane na povratku. Položaj skoka unutar koraka nije certificiran.

| Završni član | Vrijednost |
|---|---:|
| $\int W A_j$ | +1.119391 |
| $\int W C_2$ | −0.081780 |
| $\int W M_{\rm time}$ | +0.001674 |
| $-\int w F'h$ | −0.003059 |
| Zajednički povrat $\mathcal P$ | **+1.036226** |
| $-\mathcal Q$ | **−1.098172** |
| JF2 | −0.0619463 |
| Izravni integral | −0.0619834 |
| Pohrana s memorijom | −0.0620085 |
| R5 | −0.0619467 |

Sam član s J iznosi **101,93 %** kvadrata. Zajednički povrat iznosi **94,36 %**. Defekt JF2 prema izravnom integralu je +0.00003709, a najveći apsolutni defekt među rezovima 0.00009079 na k = 340. Uz svaki drugi vremenski čvor i isti kraj JF2 je −0.0618080. Na k = 160 JF2 je −0.0592248, uz polukorak −0.0592275. Zadnja aktivna uzorkovana maska na k = 452 obuhvaća dvije ćelije. Na k = 456 i kasnijim pregledanim čvorovima je prazna. Ova provjera obuhvaća $\int wE_F'$. Kontinuumski $\Gamma$ traži i $\int w d_F-P_m$ iz pune prostorne bilance. Diskretna lančana provjera ne potvrđuje taj dodatak ni strogu prostornu ogradu.

## 4. Toplinski rad i smjer reakcije

U [heat.cpp](heat.cpp) primijenjen je isti poludiskretni operator $N=v+\nu Lu$, $N_t=J+\nu Lv$. Uvrštavanje $N_t+\nu LN$ u JF3–JF4 zadržava povratnu silu s predznakom. Prijašnji dio toplinskog polja ovdje je $LH_{t-t_1}u(t_1)$. Na 2556 parova $t_1\le s\le t\le t_{71}$ računamo Parsevalove sume s izvornim MAC množiteljem. Na svakom t unutarnja kvadratura završava na t, vanjska je trapezna po $\log X$. Panel dodira ima samo uzorkovani prijelaz. Poslije k = 71 nema novog rekorda, pa se ukupni rekordni rad više ne mijenja. Tada i dalje teče fizičko vrijeme.

| Član u jedinicama $10^{-11}\nu^2$ | Simpson unutra | Trapezi unutra |
|---|---:|---:|
| Početni rub | +0.034745 | +0.034745 |
| Gramov član | +4.163786 | +4.162527 |
| Povratna sila | −2.804027 | −2.803182 |
| od toga dio sa starim poljem | −0.758714 | −0.758831 |
| od toga dio s novim poljem | −2.045313 | −2.044351 |
| Zbroj JF4 | +1.394504 | +1.394089 |
| Izravno iz krajeva | +1.394332 | +1.394332 |

Povratna sila uklanja oko **67,34 %** Gramova člana. Oba sastojka reakcije ovdje su negativna. U [ranijem udvostručenju](../../../ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment10/extreme_regeneration/doubling_cut/jerk/README.md) dio s novim poljem bio je pozitivan. Različiti pokusi zato ne podupiru univerzalni predznak tog dijela. JF4 sa Simpsonovom unutarnjom kvadraturom razlikuje se od izravnog rezultata za +0.0123 %. Kontrola polukoraka daje +1.394993. Rad se ne dodaje u JF2.

## 5. Puna tangenta i granica prostorne provjere

Za svako odabrano polje u [tangent.py](tangent.py) korigiramo fazu ploha s $e^{-ik_i h/2}$, zadržimo $|k_i|\le K$, projiciramo kontinuiranim Lerayem i koristimo $n>6K$ kako bi kvadrat kubičnog J bio razlučen. Time se računa puni $J=-\mathbb P DG(u)[v]-\nu Lv$ bez odsijecanja novonastalih viših modova. Provjeravamo i identitet $\langle v,J\rangle=-\langle v,(v\cdot\nabla)u\rangle-\nu Q_Z$. Na izvornom k = 21 i K = 20 dobivamo $\dot Y=2.072099748$, u skladu s [prijašnjom tangentom](../../evidence/NS-LOW-BAND-DEBIT01/morning-drnas/temporal-w-shell-audit/README.md).

U k = 71 za K = 16, 20, 24 dobivamo $B_J=-31.3713,-41.8172,-52.8981$. Vrijednost MAC je −22.6934. Kod K = 20 advektivno proširenje $DG(u)[v]=(v\cdot\nabla)u+(u\cdot\nabla)v$ daje redom −75.4614 iz konvekcije, +35.2084 iz tlačnog dijela v, −0.3585 iz viskoznog dijela v i −1.2057 iz završne difuzije. Izravno sparivanje s $\nabla p_t$ iščezava. Ovaj tlak u v i centrirani tlačni Hessian iz izvornog zapisa različite su kontrakcije.

Na k = 123 MAC daje $\dot Y=+0.04336$, a interpolant K = 20 daje −0.12154. Razlučivanje je posebno slabo oko vrha. Na kasnim poljima istog ponavljanja interpolant K = 20 mijenja predznak $B_J$ između k = 3808 i 3872. Na izvornom završnom polju sva tri odabira K daju približno $+3.74941\cdot10^{-9}$. To podržava kasni predznak. Precizno vrijeme 212.19952 odnosi se samo na lokalni MAC račun.

## 6. Prati li trzaj materijalni ostatak kroz pad?

![Trzaj, povrat i materijalni ostatak](data/povrat.png)

**Najjači porast nakon već nastalog minimuma** na uzorkovanim rezovima dobivamo iz $\max_i(\Gamma_h(t_i)-\min_{j\le i}\Gamma_h(t_j))$. Ovaj test koristi samo dotadašnji minimum. Nakon zadnjeg rekorda enstrofije k = 71 slijedi pad sve do završetka. Od k = 93 do 260, odnosno od 1.561670 do 4.687196, zbroj s rubovima raste od −0.03620765 do −0.03330142. Raniji negativni doprinos pokriva sav taj rast. Na svih 589 kasnijih rezova i $\mathcal P-\mathcal Q$ i $\Gamma_h$ ostaju negativni.

| Promjena od k = 93 do 260 | Iznos |
|---|---:|
| Sam trzaj manje vremenski kvadrat | +0.037850 |
| Uz konvekciju, migraciju, pomak i završni rub, $\Delta(\mathcal P-\mathcal Q)$ | −0.005048 |
| $\Delta(\mathcal D-P_m)$ | +0.007962 |
| Zbroj preko JF2 | +0.002914 |
| Izravna promjena $I_{R,h}$ | +0.002371 |
| Promjena razlike pohrana na rubu | +0.000535 |
| Izravna promjena $\Gamma_h$ | **+0.002906** |

Dakle, u tom intervalu sam trzaj pretjeruje u iznosu povrata. Konvekcija ubrzanja donosi −0.054145. Nakon svih vremenskih članova preostaje negativna razlika. Pozitivni pomak u konačnoj bilanci dolazi od prostornog dijela. Najveći uzorkovani višak $\int W A_j-\mathcal Q=+0.0258231$ dolazi tek na k = 288, $t=5.276269$. Tada je $\Gamma_h=-0.033480$. Još kasnija promjena predznaka $B_J$ u §2 događa se izvan aktivne maske. Ekstremi tih triju testova nisu istodobni.

### Diskretna gustoća i provjera prijenosa

[Izvedba](material.cpp) i [bilanca](material.py) prate [CORE (1)](../../../ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment10/extreme_regeneration/doubling_cut/CORE.md) na ćelijama. Preciziramo prostorni izbor jer točkasto uklanjanje m ovisi o lokalnoj gustoći. Neka je $\eta_f(g)=(g+b)l_f-(g-f)_+$, $\phi_f=e l_f$. Za šest susjeda y ćelije x i korak mreže $\delta$ uzimamo
$$
 D_{r,f}^h(x)=\frac{\nu}{\delta^2}\sum_{y\sim x}\big[\eta_f(g_y)-\eta_f(g_x)-l_f(x)(g_y-g_x)\big],\qquad
 D_{a,f}^h(x)=\frac{\nu}{\delta^2}\sum_{y\sim x}l_f(x)(g_y-e_x\cdot G_y).
$$
Oba izraza su nenegativna. Zbroj je $\nu(\phi_f\cdot L_hG-L_h\eta_f)$. Pišimo $d_F^h=D_{r,F}^h+D_{a,F}^h/4$, $D_f^h=D_{r,f}^h+D_{a,f}^h$. Transport $B_h q$ je divergencija toka s plošnom brzinom i aritmetičkom sredinom susjednih q. Postavimo
$$
 R_h=G_t+B_hG+\nu L_hG,\qquad
 c_h=\phi_{\bar F}\cdot B_hG-B_h\eta_{\bar F},
$$
$$
 \mathscr K_h=\phi_{\bar F}\cdot R_h-\bar F'\frac{(g-\bar F)_+}{b+\bar F}
 +d_F^h-D_{\bar F}^h-c_h.
$$
$G_t$ dolazi iz diferenciranja istog MAC toka uz puni projicirani v. Oduzimanje $c_h$ daje točno $(\partial_t+B_h+\nu L_h)\eta_{\bar F}+d_F^h$. Stoga je na svakom polju $\langle\mathscr K_h\rangle=E_{\bar F}'+\langle d_F^h\rangle$ do maksimalne pogreške $1.48\cdot10^{-15}$. To je odabrana diskretna bilanca. Na ćelijama uz prag susjedne razlike mogu dati doprinos i preko granice maske.

Uklanjamo samo $m_h=\min((\mathscr K_h)_+,\nu\sqrt{Z_0/U_0}\,g^{3/2}/\sqrt Z)$. Uz $\mathcal D=\int w\langle d_F^h\rangle$, $P_m=\int w\langle m_h\rangle$ i $I_{R,h}=\int w\langle\mathscr K_h-m_h\rangle$ uspoređujemo
$$
 \Gamma_h=I_{R,h}+[w(E_F-E_{\bar F})]_{t_1}^T
 \quad\text{i}\quad \mathcal P-\mathcal Q+\mathcal D-P_m .
$$
Član s $dw$ u razlici pohrana iščezava na kontaktima. Na k = 1 početni rub ima nenultu vrijednost. Desni izraz već sadrži oba ruba. Trapezne kvadrature ostavljaju mali rezidual.

| Završetak | Iznos |
|---|---:|
| Sve negativno u $I_{R,h}$ | −0.09431348 |
| Preostalo pozitivno | +0.06077523 |
| $I_{R,h}$ | −0.03353824 |
| Razlika rubova | −0.00026488 |
| $\Gamma_h$ iz gustoće i rubova | **−0.03380312** |
| $\mathcal D$ i $P_m$ | +0.03371021 i +0.00554834 |
| Preko JF2 | −0.03378441 |
| Preko izravnog vremenskog integrala | −0.03382149 |
| Preko pohrane | −0.03384662 |

[Prostorni zbrojevi](data/main_material.csv.gz) i [svi rezovi](data/main_residual.csv.gz) čuvaju dvije dodatne kontrole. Bez korekcije $c_h$, uz ponovni lokalni račun m, završava se na −0.03267899. Potpisani integral korekcije je +0.00085706, a integral apsolutnih iznosa 0.06420533. Zamjenom susjednih razlika centriranim derivacijama G u radijalnom i kutnom članu bez korekcije dobivamo −0.03028927, uz prostorni defekt +0.00809463 prije oduzimanja m. Najveći porasti u ovim dvjema kontrolama iznose +0.00323849 i +0.00400338 te oba završavaju na k = 261. One pokazuju osjetljivost na izbor diskretizacije. Za strogu kontinuumsku tvrdnju ostaje potreban nadzor prostornog integrala na sve finijim mrežama, posebno oko oštrih pragova. Ovaj pokus ne daje univerzalnu log-log ogradu.

## 7. Kontrole i ponavljanje

U [usporedbi s arhivom](data/errors.csv.gz) maksimalne relativne razlike na svih 5579 vremena iznose $9.11\cdot10^{-7}$ za U, $7.72\cdot10^{-7}$ za Z i $1.60\cdot10^{-6}$ za D. Na 590 dijagnostičkih vremena maksimalne apsolutne razlike za Y i $\dot Y$ su $1.42\cdot10^{-7}$ i $8.78\cdot10^{-6}$. U završnom polju norma razlike podijeljena normom ponavljanja iznosi $1.83\cdot10^{-6}$ u $L^2$. Nakon primjene $I+L_h$ i dijeljenja normom izvornog polja u toj metrici dobivamo $1.48\cdot10^{-5}$. Time se ne doseže razina $10^{-6}$ za $H^2$. Ta usporedba obuhvaća cijelu dugu evoluciju. Svih 57 izvornih koraka s $Y>0$ nosi upozorenje razlučivanja, od toga 41 s oznakom 2 i 16 s oznakom 3. Oba vrha imaju oznaku 3.

Ukupna bilanca od prvog polja daje $\int B_J=-76.12400$ i $\int Q_Z=+76.71400$. Razlika između stvarne promjene Y i zbroja trapeznih integrala iznosi +0.000477. Na gušćem izvornom zapisu od k = 0 razlika između promjene Y i integrala $\dot P-\dot D$ iznosi +0.000532. U izračunu maksimuma razlika načina zbrajanja u više dretvi i u jednoj dretvi na kontaktu daje odstupanja X reda $10^{-13}$. Arhivski $J_+$ je skalar iz izvornog testa. Ne koristimo ga kao mjeru $u_{tt}$.

[Kontrola s polukorakom](data/half_residual.csv.gz) slijedi isti početak i 354 zajednička izlazna vremena kroz k = 456. Najveći uzorkovani oporavak je na istim koracima 93 i 260, s iznosom +0.00290557. Najveća apsolutna razlika za $\Gamma_h$ na svim zajedničkim rezovima je $9.03\cdot10^{-7}$. Završni $\Gamma_h$ te kontrole iznosi −0.03380401. Posljednja neprazna uzorkovana maska opet je na k = 452. Kontrola vremenske evolucije zadržava iste čvorove vanjske kvadrature.

### Kako provjeriti

Za provjeru iz priloženih sažetih podataka u ovoj mapi dovoljni su Python 3.11+, NumPy 2, SciPy i Matplotlib. Naredbe pokrenuti bez optimizacije koja isključuje provjere.

```bash
python3 -B verify.py
python3 -B figure.py
```

[Potpuno ponavljanje](reproduce.sh) koristi i pandas, g++ s C++17 i OpenMP, FFTW3 u dvostrukoj preciznosti s OpenMP, Linux x86-64 i oko 6 GB slobodnog prostora. Ulaz je izvorni ZIP s početka teksta. Zadaje se prazan radni direktorij. Skripta obnavlja tablice i grafove u ovoj mapi. Sirova polja ostaju u radnom direktoriju.

```bash
work=$(mktemp -d)
sh reproduce.sh "$work" /put/do/DRNAS-1798051733318-64x3-1798051810949.zip
```

Za provjeru su korišteni Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, pandas 2.2.3 i Matplotlib 3.10.8. [Sažetak](data/summary.json) sadrži usporedbe polja, vremenskih integrala i toplinskih kvadratura. [Izvorni koraci](data/history.csv.gz) i [590 dijagnostičkih vremena](data/main_prefixes.csv.gz) imaju različitu gustoću. Spajaju se preko stupca k.
