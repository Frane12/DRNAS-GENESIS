# FT30-GND03 — rotacija vrtložnosti i promjena oblika naprezanja
Nastavak FT30-GND02 (d9ac1f1761bed75e246aec59022ab44fc2fb3d22). Egzaktan izvod i ograničeni periodički Fourier-Galerkin pilot; R³ UNKNOWN.

## 1. Izvod i oštra ograda
Za pozitivni normalizirani filtar v=G*u, U=tau/tr(tau), w=curl v, q=|w|>0, xi=w/q i D_v=∂t+v·grad, a=xi^T U xi.
D_v a=R+B, R=2(D_v xi)^T U xi, B=xi^T(D_v U)xi.
R mjeri promjenu smjera vrtložnosti, B promjenu normaliziranog tenzora subfilterskog naprezanja; B nije nužno samo deformacija materijalne čestice. Oba imaju jedinicu T^-1.
Budući da xi·D_v xi=0 i 0<=U<=I (PSD, trag 1), Cauchy daje
|R| <= 2|D_v xi| sqrt(xi^T U² xi-a²) <= 2|D_v xi| sqrt(a(1-a)).
Druga nejednakost slijedi iz U²<=U. Konstanta je oštra: rank-one U=e1e1^T, xi=(cos θ,sin θ,0), D_v xi=θ'(-sin θ,cos θ,0). R=-2θ' cos θ sin θ. Za a=0 ili 1 R=0, ali općenito B nije određen vrijednošću a. Definiramo C=1-|R+B|/(|R|+|B|), za nenulti nazivnik, kao trenutačni udio poništavanja magnituda (0 do 1). C nije energetski gubitak.
Egzaktne kontrole cijelobrojne: 9984/9984, 2408 jednakosti. Za x,y nenulte cijele vektore s x·y=0, T=v v^T ili v v^T+2 z z^T, q0=x·x, m=tr T, A=x^T T x, provjereno q0(y^T T x)^2 <= |y|² A(m q0-A). x,y,v iz {-1,0,1}³ bez nule; z=(1,2,-1). Izvod ne ovisi o testovima.

## 2. Numerička provjera na punim nelinearnim 3D putanjama
Ponovno izvršene tri postojeće FT30 putanje jer spremljeni tragovi nisu sadržavali R,B, te tri nove prostorno-vremenske kontrole. Prvih osam stupaca svih triju ponovljenih arhiva identično (maks. razlika 0). Isti početni uvjeti, 24 čestice, Gaussov filtar l=.30, q>=.2, t=0..1.2, izlaz .05; 2/3 rez, 2N padding, RK4. Isti kriterij uzorkovanog obrata filtrirane beta_v u h=.1, isti prag, bez budućih podataka u skoru. Viskoznosti .02 TG i .08 random; učinak početnog polja i viskoznosti nisu odvojeni međusobno.
| polje | N | dt | prozori | pozitivni | mean abs R (pozitivni) | mean abs B (pozitivni) | AUC abs R | AUC abs B | AUC -abs beta_v |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| TG |24|.01|552|34|.01955076|.07064033|.608335|.427493|.929537|
| TG |32|.01|552|34|.01950941|.07060106|.604758|.426641|.928969|
| TG |32|.005|552|34|.01950941|.07060106|.604758|.426641|.928969|
| random |24|.01|544|8|.58551911|.25072812|.855877|.737640|.855877|
| random |32|.01|543|8|.58393359|.24936054|.857243|.736916|.863318|
| random |32|.005|543|8|.58393357|.24936054|.857243|.736916|.863318|

Ukupno 3286 preklapajućih prozora, 126 pozitivnih prozora, ne neovisni događaji. Na N32 dt=.005: TG omjer mean abs B / mean abs R u pozitivnim prozorima 3.62; slučajno mean abs R / mean abs B 2.34. Suprotni predznaci R,B u 47.06% odnosno 50% pozitivnih prozora. Prosječan C=.16846 odnosno .24490; izvan pozitivnih prozora .12400 odnosno .33563. AUC C=.545878 odnosno .407710. Samostalni geometrijski skor ne nadmašuje -abs beta_v. Osam pozitivnih slučajnih prozora je mali uzorak; nisu trenirani ili validirani kombinirani prediktori.

| kontrola | zajednički uzorci | MAE R | MAE B | različiti predznaci beta_v |
|---|---:|---:|---:|---:|
| TG24 / TG32, dt=.01 |600|.000389292|.001886691|0|
| TG32 .01 / .005 |600|6.84009e-11|1.80179e-10|0|
| random24 / random32, dt=.01 |591|.002215769|.002641780|0|
| random32 .01 / .005 |591|3.08956e-9|3.20998e-9|0|

Ovo je uparena kontrola osjetljivosti, ne dokaz konvergencije u kontinuumu. D_v a=R+B je računski identitet (nije neovisan test). Nema novog univerzalnog okidača obrata, nema dokaza kauzalnosti niti nefiltriranog materijalnog paketa iz ove dijagnostike.
## 3. Reprodukcija
DRNAS_FT30_GND03_split.zip, SHA256 f4711194c679533b840afac9dc4f9725d8d60a0d299a19bc1a784c3a72b900f7, ZIP CRC PASS; šest NPZ tragova, run.py, audit.py, audit.json, exact_controls.json i logovi. Stupci D: q,a,D_v a,beta_v,rezerva geometrijske ograde,rezidual beta bilance,m,min eig tau,R,B. Komande OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python run.py N dt case (N/dt: 24/.01, 32/.01, 32/.005; case tg ili random), python audit.py. ZIP lokalno isporučen, binarni GitHub prijenos nije izvršen. Nije izrađen novi puni PDF niti pokrenuta zasebna native Core verifikacija. Sljedeće: testirati oba mehanizma pri istim viskoznostima, više l i novim nezavisnim poljima, te uvjetovanu dodatnu prediktivnu vrijednost nad beta_v i D_v beta_v; povezati B s filtriranom bilancijom tau uključujući tlak, transport trećeg reda i viskoznost. Ne ponavljati ove putanje bez nove dijagnostike. Globalna regularnost R³ UNKNOWN.
