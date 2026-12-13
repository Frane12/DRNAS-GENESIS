# COMPOSITE54 — vanjsko napajanje, transportni komutator i kritični sat deformacije
13.12.2026. Nastavak CORE-COMPOSITE53, 47–52, 43–46 i TAIL30. Neforsirani nestlačivi 3D NS, ν>0. R³ OPEN. Analitički dio za glatka dovoljno opadajuća solenoidalna polja; periodička numerika nije kontinuumski certifikat. Native CORE NOT_RUN.

## 1. Iz punog operatora
W_K(r)=clip((r²/K²−1)/3,0,1), F_K=<u,W_Ku>/2, J_K=<W_Ku,N(u)>, D_K=ν<∇u,W_K∇u>, N=−P_Leray[(u·∇)u]. F'_K=J_K−D_K, D_K≥2νK² F_K. Ovdje F_K označava glatki, ne oštri rep. v=P_{r<K/2}u, w=u−v, L=I−W_K. N(v,v) nema potpore r>K, pa W_K N(v,v)=0. Egzaktno J_K=T+A+B, T=−<W_Kw,(v·∇)w>, A=−<W_Kw,(w·∇)v>, B=−<W_Kw,(w·∇)w>. Projekcija tlaka može se ukloniti samo iz ovih skalarnih produkata jer je testno polje solenoidalno; ostaje u evoluciji.
Definiraj l_v=(2π)^(-3/2)∫ |q||vhat(q)| dq, l_m=(2π)^(-3/2)∫ |q|(1−W_K(q))|what(q)| dq na R³; na T³ odgovarajući zbroj Fourierovih koeficijenata normaliziranog prosjeka. Iz antisimetrije v·∇, T=−(1/2)<w,[W_K,v·∇]w>. U Fourieru k=l+q, q·vhat(q)=0; stoga |l·vhat|=|k·vhat|≤min(|k|,|l|)|vhat|. Lipschitz konstanta W_K je 4/(3K). Kad je W_K(k)≠W_K(l), min(|k|,|l|)<2K, max≤5K/2, jer |q|<K/2. Cauchy/Young konvolucija daju
|T|≤(4/3)l_v ||P_{r≤5K/2}w||².
|A|≤l_v||W_Kw|| ||w|| iz ||∇v||op,∞≤l_v.
|B|=|<Lw,(w·∇)w>|≤l_m||w||² iz ukupnog poništenja samotransporta i parcijalne integracije.
Stoga |J_K|≤B_K=(4/3)l_v||P_{r≤5K/2}w||²+l_v||W_Kw||||w||+l_m||w||²≤[(7/3)l_v+l_m]||w||². Egzaktno razlaganje, ograde nisu zatvorena jednadžba u energiji. T i A mogu imati oba predznaka. Ne pretpostavljati da se triade odvijaju samo između susjednih ljuski.

## 2. Novi dovoljni kriterij kroz cijeli lanac
μ=2νK², τ=1/(νK²), h=1−exp(−2). L_K=(7/3)l_v+l_m. A_K=sup ∫_a^b exp(−μ(b−s)) L_K(s) ds kroz SVE prozore duljine ≤τ na [0,T). I_K=sup [∫_a^b exp(−μ(b−s)) J_K(s)ds]_+ istih prozora. Budući da W_{K/4}=1 na r≥K/2, ||w||²≤2F_{K/4}. Otuda I_K≤2 A_K sup F_{K/4}. Odvojeno se može zadržati potpisani neto J_K−(D_K−μF_K) umjesto J_K; isti argument i uži I_K. Nema dvostrukog brojanja disipacije.
Egzaktna jednadžba s integrirajućim faktorom i dijeljenje unatrag u prozore τ daju sup F_K≤F_K(0)+I_K/h. Za M_K=(K/ν²)sup F_K i S_K=I_K/(sup F_{K/4}), nula ako nazivnik nula:
M_K≤(K/ν²)F_K(0)+(4 S_K/h)M_{K/4}≤(K/ν²)F_K(0)+(8 A_K/h)M_{K/4}.
Dovoljno je limsup S_K<h/4≈.21616617919 ili jača (stroža) norma-premisa limsup A_K<h/8≈.10808308960. Dyadički iterirati po dvije podsekvence, početni ostatak teži nuli za H¹ podatak. Tada M_K→0; oštri rep na 2K≤F_K, pa njegov kritični normalizirani supremum također teži nuli. Nastavak samo uz standardnu repnu lemu iz COMPOSITE43/TAIL-POOL09, ne nova provjera te leme. Ovo nije isti funkcional/prag kao COMPOSITE43 .17005978.
Energetski zakon sam nije dovoljan: L_K≤c K^(3/2)||∇u||₂ preko Fourier Cauchy, pa na prozoru τ integral ≤c K^(1/2)ν^(-1/2)(∫_I||∇u||²)^1/2. Konačna ukupna disipacija ne daje potrebnu brzinu nestajanja po prozorima. Uniformna premisa ostaje otvorena.

## 3. Izvršeni lokalni pokusi
Šest 3D periodičkih Fourier–Galerkin RK4 integracija, strogi 2/3 rez, isti aktivni/reverse i mixed seed4701 kao 53. K=2,4,8,12. 84 vremenske snimke, 336 skalnih dijagnostika, 3062 preklapajuća prozora, 116 punih viskoznih prozora (samo mixed). Puni projicirani rotacijski operator i zasebno advektivno razlaganje T,A,B. Max split 1.1102230246251565e−16; max low-low 2.1677438115650234e−20; min slack pojedinačnih/ukupnih ograda 0, bez opažene povrede. Max endpoint defect .0028701736293482716 zbog komadno-linearne vremenske kvadrature, ne intervalno. Odluke o sup samo uzorkovane.
|N|ν|dt|T|obitelj|max S|max A|puni prozori|
|---|---|---|---|---|---|---|---|
|32|.001|.005|.12|active|.0721835869853|2.91634910063|0|
|32|.001|.005|.12|reverse|.0268510839953|2.94128935236|0|
|32|.001|.0025|.12|active|.0721835870719|2.91634909938|0|
|40|.001|.005|.12|active|.0720954170152|2.94073555069|0|
|24|.05|.02|1.32|mixed|.0006383702842|5.02971479988|58|
|32|.05|.02|1.32|mixed|.0102620343531|7.66696350041|58|
Svih 24 uzorkovanih S maksimuma ispod .216166; S izračunat za J, bez dodatne disipacije. Svih 24 uzorkovanih A maksimuma IZNAD .108083: norma-premisa ne zatvara nijedan ispitani skalni maksimum. Oštar lokalizirani B_K smanjuje max ponderiranu ogradu do 20.42% u usporedbi s grubom, ali ostaje vrlo širok. Npr. aktivni N32 K2: max J impuls .072184, max B_K impuls .749786. Negativni rezultat: apsolutne norme ne obuhvaćaju dovoljno fazna i vremenska poništenja. Aktivni slučajevi nemaju pune viskozne prozore; mixed N24/N32 nema prostornu konvergenciju. Ne prenositi periodičke podatke u R³ dokaz.
Reprodukcija DRNAS_COMPOSITE54.py uz 47 i 51. SHA256 koda d5ff8df1f6575bc1ae3289149602b78547d2b948cae348d79a4dae98b96f4eb0; JSON 62f2b4489b8a87af5b6fd6c9d80bf77376e359ce0f8c3dcce36447437fcad609. Lokalno isporučeni u razgovoru; ne tvrdi se da su sirovi prilozi uploadani. Glavni PDF nije mijenjan.

## 4. Dalje
COMPOSITE55: zadržati znak T, A, B unutar istog vremenskog integrala, derivirati njihov razvoj iz N'(u) i Hessiana tlaka; kontrolirati punu ekskurziju i unaprijed napunjeni rep. Cilj je uniformni S_K, ne forsirati neuspjelu normu-premisu A_K. Ne tvrditi univerzalni pad deformacije ili globalnu regularnost.