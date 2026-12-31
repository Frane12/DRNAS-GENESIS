# DRNAS — grana A: provjera logaritamskog jaza i kontratest predznaka

31. prosinca 2026. **A je OPEN; globalna regularnost je OPEN.** ¾D₃ nije korišten. Ova bilješka daje točan algebarski dio redukcije i novi lokalni kontratest u punoj neforsiranoj 3DNS na ℝ³. Ne tvrdi se da su njime neovisno provjereni svi raniji lemati ni da je dokazana tražena gornja ograda.

Polazište: [main, commit 96213e5](https://github.com/Frane12/DRNAS-GENESIS/commit/96213e5a0d3afba8f19ca9fa1800aaadf016f905), posebno (L1), (L2), (L8)–(L10) i §4.1. Notacija Bernoullijeva funkcija `B` u nastavku razlikuje se od idealnog rada `𝓑_id`.

## 1. Što se može zaključiti iz već postavljenog jaza

Za glatko solenoidalno polje pišemo

\[
Z=\tfrac12\int|\omega|^2,\quad
Q(u)=\int\omega\cdot S\omega-\nu\int|\nabla\omega|^2=Z',
\]
\[
\mathcal B_{\rm id}(u)=\int\lambda_{\max}(S)|\omega|^2
 -\nu\int|\nabla|\omega||^2.
\]

Za $\xi=\omega/|\omega|$ gdje $\omega\ne0$ i $d_{\rm dir}=|\nabla\omega|^2-|\nabla|\omega||^2$ vrijedi egzaktno

\[
\mathcal B_{\rm id}-Q
=\int(\lambda_{\max}-\xi^TS\xi)|\omega|^2
 +\nu\int d_{\rm dir}\ge0.\tag{1}
\]

Na intervalu $I_j=[t_j,t_{j+1}]$ s krajnjim vrijednostima $R_j,2R_j$, bez pretpostavke monotonosti,

\[
\int_{I_j}\frac{Q}{Z}\,dt=\log 2.\tag{2}
\]

Ako vrijedi raniji (G3) u obliku
$\nu\int_{I_j}\int d_{\rm dir}\,dx\,dt\ge\delta_G R_j$ s jednim $\delta_G>0$ za sve dovoljno kasne rekorde, onda $Z\le2R_j$ i (1)–(2) daju

\[
\int_{I_j}\frac{\mathcal B_{\rm id}(u)}{Z}\,dt
\ge\log2+\frac{\delta_G}{2}.\tag{3}
\]

Ovo je provjera implikacije (G3) ⇒ (L1), ne samostalni audit čitavog dokaza (G3), uniformne kompaktnosti ni prijenosa na visoki filtar. Viskozni smjerni gubitak dio je već prisutne disipacije u $Q$ i ne dodaje se drugi put. Za $v_j=P_{>K_j}u$ vrijedi ista algebarska dekompozicija, ali $Q(v_j)$ nije automatski derivacija visoke enstrofije: za (L2) treba zadržati filtrirani komutator i prethodno dokazanu kontrolu pogreške.

Ako se strogi jaz (3), odnosno odgovarajući uniformni jaz $\delta>0$ za $v_j$, neovisno uspostavi, za kontradikciju je dovoljna čak i sljedeća **još nedokazana** slabija blokovska procjena za isti nazivnik i isti idealni numerator:

\[
\liminf_{J\to\infty}\frac1J\sum_{j=J}^{2J-1}
\int_{I_j}\frac{\mathcal B_{\rm id}(v_j)}{Z}\,dt
\le\log2+\eta,\qquad \eta<\delta.\tag{4}
\]

Ciljana ograda $\log2$ posebno bi zadovoljila (4). Neto identitet (2) služi za donju ogradu; on sam ne daje (4). Ni (4), ni ciljano $\eta=0$ ovdje nisu dokazani.

## 2. Puni 3DNS kontratest: istodobnost ne određuje predznak obnove

Konstruirat ćemo dva glatka, kompaktno podržana, solenoidalna početna polja na ℝ³. Za svaki njihov stvarni, lokalno postojeći neforsirani 3DNS razvoj postoji mali prostorno-vremenski cilindar oko iste fizičke točke $x_*=0$ s:

1. povoljnim predznakom $-(B-\bar B)u_r>0$;
2. $d_{\rm dir}>0$;
3. nenultom vremenskom promjenom stvarnog Poissonova izvora $q=-\Delta p=\operatorname{tr}[(\nabla u)^2]$.

U jednom primjeru ta je promjena pozitivna, a u drugom negativna. Time nije pobijena nikakva tvrdnja o beskonačnom nizu rekorda; pokazano je da se iz same lokalne istodobnosti tih triju svojstava ne može zaključiti jedan univerzalni predznak njihova mješovitog člana.

### 2.1. Periodični predložak i njegova točna lokalna računica

Stavimo $\nu=1$ i $\sigma\in\{+1,-1\}$. Definirajmo

\[
w_\sigma(x)=\sigma\left(
\sin(x_3+\pi/4),\ \sin x_1,\
\sin(x_2-\sigma\pi/3)\right).
\tag{5}
\]

$\operatorname{div}w_\sigma=0$. Matrica $\nabla w_\sigma$ ima samo cikličke izvandijagonalne članove, pa je

\[
q_\sigma=\operatorname{tr}[(\nabla w_\sigma)^2]=0.
\]

Na periodičnom torusu početni je tlak zato konstantan. Iz pune NS jednadžbe, uključujući viskoznost, izravnim deriviranjem dobiva se

\[
\left.\partial_tq_\sigma\right|_{t=0,x=0}
=-\sigma\frac{3\sqrt2}{2}.\tag{6}
\]

Viskozni doprinos u tom trenutku iščezava jer je $\Delta w_\sigma=-w_\sigma$ i $q_\sigma=0$. Na istoj točki

\[
w_\sigma(0)=\left(\sigma\frac{\sqrt2}{2},0,-\frac{\sqrt3}{2}\right),
\quad
\omega_\sigma(0)=\sigma\left(\frac12,\frac{\sqrt2}{2},1\right),
\quad d_{\rm dir}(0)=1,\tag{7}
\]
\[
\nabla\left(\tfrac12|w_\sigma|^2\right)(0)
=\left(0,-\sigma\frac{\sqrt3}{4},\frac12\right),
\quad
-w_\sigma(0)\cdot\nabla\left(\tfrac12|w_\sigma|^2\right)(0)
=\frac{\sqrt3}{4}.\tag{8}
\]

Sam periodični predložak nije konačnoenergetsko polje na ℝ³. Sljedeći korak tu razliku uklanja i zadržava puni, kanonski tlak.

### 2.2. Kompaktna solenoidalna realizacija na ℝ³

Neka je $\chi\in C_c^\infty(\mathbb R^3)$ jednaka 1 na $B_1$ i 0 izvan $B_2$. Uzmimo vektorski potencijal

\[
A_\sigma(x)=\sigma\bigl(\cos(x_2-\sigma\pi/3),
\cos(x_3+\pi/4),\cos x_1\bigr),\quad
\nabla\times A_\sigma=w_\sigma,
\]

pa za dovoljno velik $R$ postavimo

\[
u_{\sigma,R}=\nabla\times[\chi(x/R)A_\sigma(x)].\tag{9}
\]

Ovo je jedno glatko, kompaktno podržano, divergencijski slobodno početno polje za neforsiranu 3DNS na ℝ³. U $B_R$ je potpuno jednako $w_\sigma$, stoga ondje vrijedi $q=0$, a (7) ostaje egzaktno. Polja $u_{\sigma,R}$ i periodični predlošci jednoliko su ograničeni u $L^\infty$, neovisno o $R$.

Kanonizirani tlak $p_{\sigma,R}$ određen je cijelim poljem. Na svakom unaprijed fiksiranom kompaktnom skupu oko 0 vrijedi

\[
|\nabla p_{\sigma,R}|\le C R^{-1},\qquad
|\nabla^2p_{\sigma,R}|\le C R^{-2}.\tag{10}
\]

Razlog: razlika tenzora $u_{\sigma,R}\otimes u_{\sigma,R}-w_\sigma\otimes w_\sigma$ iščezava u $B_R$ i jednoliko je omeđena; za derivaciju reda $k\ge1$ jezgra tlakova operatora ima rep $O(|x|^{-3-k})$, čiji integral izvan $B_R$ iznosi $O(R^{-k})$. Periodični tlak predloška konstantan je, a njegove derivacije su nula. U ovom koraku ne dodjeljujemo tlak lokalno ni ne odsijecamo njegov doprinos: uključena je udaljena zona preko (10).

Iz (6) i (10), na stvarnom NS razvoju s početkom (9), slijedi

\[
q_t(0,0)=-\sigma\frac{3\sqrt2}{2}+O(R^{-2}),\qquad
-w(0)\cdot\nabla B(0)=\frac{\sqrt3}{4}+O(R^{-1}),\tag{11}
\]

gdje je $B=|u|^2/2+p$ i $w(0)=u_{\sigma,R}(0)$. Za dovoljno velik $R$ promjene izvora imaju suprotne predznake, dok je druga veličina u oba slučaja pozitivna. Lokalna glatka 3DNS egzistencija i kontinuitet daju pozitivan vremenski interval; račun se ne odnosi samo na polje bez evolucije.

### 2.3. Ista kugla, ista mala ljuska i isti cilindar

Neka je $\bar B(\rho)$ kutni srednjak $B(\rho\theta)$, a $u_r=u\cdot\theta$. Glatkoća i razvoj oko $x_*=0$ daju, za oba predloška nakon izbora velikog $R$,

\[
-\int_{\mathbb S^2}(B-\bar B)u_r\,d\theta
=\frac{\pi\sqrt3}{3}\rho
 +O(\rho/R+\rho^2)>0\tag{12}
\]

za dovoljno malen $\rho>0$. Dakle pozitivan je čak i potpisani integral po cijeloj maloj sferi, ne samo u jednoj točki. Na točki $x=\rho e_3$ posebno je

\[
-(B-\bar B)u_r
=\frac{\sqrt3}{4}\rho+O(\rho/R+\rho^2)>0.\tag{13}
\]

Uzimanjem otvorene okoline te točke i potom kratkog vremenskog intervala zadržavamo (13), $d_{\rm dir}>0$ i predznak $q_t$. Da usporedba bude u točno istim varijablama kao na mainu, uzmimo **samo kao koordinatnu referencu** $T=1$, $h=1-t$, $s=-\log h$, $y=x/\sqrt h$ i $Q=h^2q$. $T=1$ nije pretpostavljeni singularni trenutak ovog primjera. Na početku je $q=\nabla q=0$ u okolini 0, pa je

\[
Q_s=h^2[hq_t-2q-\tfrac12 x\cdot\nabla q]=q_t
\qquad (t=0).\tag{14}
\]

Iz kontinuiteta, nakon prelaska na dovoljno mali pozitivan početni $s$ i sužavanja cilindra, $D_dQ=[Q(s)-Q(s-d)]/d$ za sve $0\le d\le d_*$ ima isti nenulti predznak kao $Q_s$ na tom cilindru. Za $d=0$ uzima se $D_0Q=Q_s$. Dakle u dva potpuno dopuštena primjera $D_dQ\,[-(B-\bar B)V_r]$ ima suprotne predznake dok su povoljna Bernoullijeva korelacija i smjerni gubitak pozitivni.

## 3. Značenje za granu A

- Rezultat je lokalni kontratest **pune, neforsirane** 3DNS dinamike i uključenog kanonskog tlaka; polje (9) ima konačnu energiju. (6)–(8) i konstante u (12)–(13) provjereni su i simboličkom diferencijacijom.
- Primjeri su kratkovremeni i ne konstruiraju A-putanju, beskonačne rekorde, hipoteze terminalne koncentracije ni globalni slom. Ne dokazuju i ne pobijaju (L2).
- Zatvaranje A mora zato koristiti dodatnu **kumulativnu, potpisanu informaciju na istoj putanji**, uključujući puni tlak, rubove i povratke. Gola pozitivnost $|D_dQ|^2$, $d_{\rm dir}$ i dotoka ne daje traženi predznak njihove međusobne korelacije.
- Identitet stvarnog rada (2) upotrijebljen je samo pri donjoj procjeni (3). U kontratestu i traženoj neovisnoj gornjoj ogradi nije upotrijebljen drugi put. Nema novog troška $\tfrac34D_3$.