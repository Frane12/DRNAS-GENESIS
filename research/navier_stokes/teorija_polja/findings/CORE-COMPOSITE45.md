# CORE-COMPOSITE45 — potpisani viskozni kredit visokih modova kroz prozor
13.12.2026. Nastavak [COMPOSITE44](CORE-COMPOSITE44.md), [COMPOSITE43](CORE-COMPOSITE43.md) i [SCHUR21](CORE-SCHUR21.md). Egzaktne analitičke relacije pod prethodnim pretpostavkama za glatki neforsirani nestlačivi NS; numerička provjera na periodičkim Galerkinovim putanjama. R³ OPEN. Native CORE NOT_RUN za ovaj korak.

## 1. Složeni impuls visokih modova bez točkaste pozitivnosti prethodnog SCHUR operatora
Zadržavamo oznake COMPOSITE43: V=W−ρU, ρ=1/16, x0=19/16, Rm=(|ξ|²−x0 K²)V, b=P_{≥Qcut}u, J_b=<Vb,N(b)>. Za fiksni H≥4K, c=P_{<H}b, h=P_{≥H}b, z=P_[H−2K,H)c, ℓ=(1−ρ−V)b, S=sym∇ℓ i g=P_{≥H}P_Leray(Sz). Po potpori ℓ, S(c−z) nema modove ≥H. Orthogonalni rezovi daju R=R_low+R_z+R_h. Iz SCHUR21:
J_b−νR = J_c−νR_low −2<h,g>−νR_h−<h,Sh>−νR_z.
J_c=<Vc,N(c)>. Rezovi su fiksni u ovom auditu. Na visokom i bufferskom pojasu Rm=(1−ρ)(|ξ|²−x0 K²)>0. P = ν Rm kao pozitivni Fourierov multiplikator na visokom pojasu.
Za I=[s,t] i w(v)=exp(−λ_K(t−v)), definiraj J_I=−2∫_I w<h,g>, D_I=∫_I w<h,Ph>, S_I=∫_I w<h,Sh>, D_z=ν∫_I w R_z, C_I=∫_I w<g,P⁻¹g>. Oznaka S_I je skalarni potpisani doprinos; može biti negativan. Tada visoki blok ℋ_I=J_I−D_I−S_I−D_z i egzaktno
ℋ_I=C_I−S_I−D_z−∫_I w||P^(1/2)h+P^(−1/2)g||².
Stoga ℋ_I≤C_I−S_I−D_z. Ovdje nije potreban prethodni a0=ν(1−ρ)(H²−x0 K²)−L>0, L≥||S||∞,op. C_I je neovisno o stvarnom smjeru h u križnom radu, ali S_I još ovisi o stvarnom polju. Ako postoje rigorozne gornje/donje granice Cbar,Sunder,Dzunder sa Cbar≤Sunder+Dzunder, cijeli visoki blok ne daje pozitivan impuls. Ako ne, zadrži preostalu potpisanu gornju granicu, uključujući negativan kredit. Ne oduzimati dvaput D_z ili S_I.

## 2. Integrirana rezerva i drugi dovoljan kriterij
Neka D_eff=D_I+S_I. Ona nije unaprijed pozitivna, ali ako D_eff>0, tada
ℋ_I≤(J_I)_+²/(4 D_eff)−(−J_I)_+−D_z
iz egzaktnog skalarnog dovršenja kvadrata COMPOSITE44. Alternativno iz Cauchyja J_I²≤4D_I C_I. Prva ograda koristi stvarni potpis sprege i integriranu rezervu; nije apriorna kontrola. Ako se rigorozno poznaju Jbar i Deffunder, izravni Jbar−Deffunder−Dzunder je još oštriji, pa se kvadratna ograda ne predstavlja kao poboljšanje u odnosu na poznatu izravnu bilancu. U slučaju D_eff≤0 ne primjenjivati taj oblik. Kompozitna ograda I_K iz COMPOSITE43 dobiva se uvrštavanjem gornje granice za ℋ_I u integral J_c−νR_low, sa zadržanim predznakom, prije uzimanja pozitivnog dijela i supremuma. Može se uzeti minimum valjanih gornjih ograda za isti impuls. Za R³ nastavak potrebne su uniformne granice na svim dovoljno finim skalama, ne samo na konačnom uzorku. Tenzorska NEAR36 disipacija opisuje drugi kritični funkcional i ne smije se automatski oduzeti od ove spektralne rezerve.

## 3. Izvršeni novi lokalni referentni pokusi
Sedam 3D periodičkih Fourier–Galerkin RK4 putanja (strict 2/3 komponentni rez, normalizirani prostorni prosjek), N32/40, seed119 iz COMPOSITE43 (prefilled; energije .02/.005/.975 u tri pojasa), T=.12, dt=.01, K=2, Qcut=.5, H=8,10,12. N32 ν=.005,.014,.02,.031,.05,.15; N40 ν=.05. Dodatno iste putanje ponovljene radi mjerenja viskozno ponderirane sprege C. 49 vremenskih snimki, 147 dijagnostika, max split defect 3.552713678800501e−15. Za svaki H i putanju 21 kandidatski prozor između snimljenih krajeva, ukupno 441. Svi krajevi imaju pozitivan Z. Integracija komadno-linearnog interpolanta s eksponencijalnom težinom, plivajuća aritmetika; nisu rigorozno ograđene sve unutarnje vrijednosti ni kontinuumski supremum. Nema punih viskoznih prozora: najkraći τ=1/(νK²)=1.6667, T=.12. K=2 i mali Qcut ne sadrže netrivijalnu udaljenu dinamiku na torusu bez sredine. Ista inicijalna obitelj, ne nezavisni holdout.
| kriterij | primjenjivi uzorkovani prozori | apsorpcija |
|---|---:|---:|
| raniji pozitivni SCHUR a0 |283|283|
| novi C_I−S_I−D_z |441|440|
| potpisana integrirana rezerva D_eff>0 |441|441|
Dodatna pokrivenost bez uzorkovane točkaste pozitivnosti a0: 157/158 za prvi novi kriterij, 158/158 za drugi. Nijedan od 441 uzorkovanog stvarnog visokog bloka nije pozitivan. Maksimum stvarnog visokog bloka −.014395139107862498; stoga testovi ne pokazuju ponašanje u situaciji stvarne pozitivne obnove. Min slack nove kapacitetske ograde 2.2176540387696883e−5; min slack Cauchyja D_I C_I−J_I²/4=7.953337514013476e−14. Min slack potpisane integrirane ograde 2.206130808055963e−5.
N32 ν=.005, cijeli zabilježeni interval [0,.12], H=10:
J_I=−.00023237724928708585, D_eff=.007060634605066432, D_z=.08235073453669745, S_I=−.00001030807696315713, C_I=.0010708848202249759. Stvarni ℋ_I=−.08964374639105097, kapacitetska ograda −.08126954163950931, potpisana −.08258311178598453. Prethodni a0 nema pozitivnost ni u jednoj snimci te putanje. Na H=8, ν=.005, jedna kapacitetska provjera ne daje apsorpciju iako stvarni blok opada; ne proglašavati univerzalni znak. N32/N40 ν=.05, H=10, cijeli zabilježeni interval: ℋ_I=−.554905199915578/−.5626813997924708; sam D_eff=.027979749318754483/.04684889068260427, što ne potvrđuje prostornu konvergenciju pojedinih komponenti. Nema neovisnog dt rafiniranja. U numerici se g dodatno projicira na zadržane modove, ne tvrdi se validacija R³ ili neodrezanog PDE.
Reprodukcija: near45_schur.py (SHA256 6e7d05271070eaca582684da7766067ca00552c16c0dc10c73638cf1ad36d3e6) i near45_window_audit.py (e7d9b498d61a80ffb6ff16086d166c6ea0cf797ac58fe96d983b2538a57daf35); JSON SHA256 481249287dab18d7929c31b4f4d45c2804a1033bd8580ed6a3000b01bc8c60f3 i 2af7c1ebd0b124a0311c59ee0b444044e94add9bdd2741da49fed6292ab279a2. Lokalni near45_evidence.zip SHA256 3676cc27810364d84a4f5dde61ca09ee60da637b6540c966f7f2488301839392, CRC PASS. Ovdje tekst, ne upload ZIP-a.

## 4. Sljedeća obveza
Kontrolirati S_I odozdo kroz stvarnu prostornu geometriju i vremensku memoriju visokog polja, umjesto maksimalne deformacije cijelog polja. Ispitati pune viskozne prozore, nepovoljne stvarno pozitivne impulse i neovisne početne podatke, istodobno kontrolirati konačnopojasni J_c−νR_low. Intervalne premise i R³ prijelaz ostaju otvoreni. Glavni PDF, native runtime i dokazna memorija neizmijenjeni.

