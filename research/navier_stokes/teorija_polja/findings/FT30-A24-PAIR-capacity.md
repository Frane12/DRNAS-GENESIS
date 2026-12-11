# FT30-A24-PAIR — geometrijski razmak i puni kritični rezidual na R³
11.12.2026. | nastavak A23-GAUSS (#362), GND11-CRITICAL (#360), CORE-FLUID01. Analitički izveden dovoljan kriterij za posebnu obitelj, egzaktne racionalne skalarne premise; neovisna PDE recenzija PENDING, opći R³ UNKNOWN.

## 1. Referenca i norme
Neforsirani nestlačivi 3D NS, ν>0, u0∈H^m, m>5/2, bez prostornog odrezivanja. u0=Σ_i a_i curl(n_i exp(-|x-c_i|²/2))+w0, |n_i|=1, div w0=0. Jedinična širina (zajedničko NS skaliranje prenosi rezultat na σ>0); a_i imaju jedinicu ν. d_ij=|c_i-c_j|/σ u skaliranim koordinatama. Referenca p=Σ_i p_i, p_i=a_i b^-5/2 (n_i×(x-c_i)) exp(-|x-c_i|²/(2b)), b=1+2νt u jediničnim koordinatama. P puni Leray, R=P div(p⊗p). Fourierova konvencija (2π)^-3 u direktnom transformatu i χ^j(f)=∫|k|^j|fhat| dk. A23 daje χ^0(p_i)=sqrt(π/2)|a_i|b^-2, χ^1(p_i)=3π|a_i|b^-5/2/4, χ^-1(P div(p_i⊗p_i))=a_i² b^-4/6. Rotacije i translacije ne mijenjaju norme. Za A=Σ|a_i|, S=Σ a_i², M²≤(π/2)A²b^-4, F_self≤S b^-4/6. M nije umanjen zbog razmaka.

## 2. Puni mješoviti rezidual
Za par i,j, r=x-(c_i+c_j)/2 i h=(c_j-c_i)/2, produkt Gaussovih eksponencijala je exp(-|r|²/b) exp(-d²/(4b)). Neka L_i z=n_i×z, ||L_i||op≤1, ||L_i L_j^T||F≤sqrt(2). Fourierov transformat r⊗r puta Gauss daje faktor (b/2)I-(b²/4)k⊗k; linearni član faktor -(i b/2)k (znak nije važan za normu). Normalizirana gustoća Fourierova Gaussa ima E|k|²=6/b i E|k|≤sqrt(6/b). Stoga integral Frobeniusove norme Fourierova tenzora jednoga uređenog produkta p_i⊗p_j omeđen je s
|a_i a_j| b^-5 exp(-d²/(4b)) [b sqrt(2)/2 + 3b/2 + d sqrt(6b)/2 + d²/4].
S q=d²/(4b), sqrt(2)≤3/2, sqrt(6)≤5/2 i 2sqrt(q)≤1+q, dobivamo
χ^-1(P div(p_i⊗p_j+p_j⊗p_i)) ≤ 2|a_i a_j| b^-4 (7/2+9q/4) exp(-q).
Ovdje je |P T k|/|k|≤||T||F, pa je uključen puni tlak/projektor; nema pretpostavke zanemarivanja nelokalnog tlaka. Ovo je gornja ograda, ne jednakost niti tvrdnja o radu stvarnih vrtloga. Za D_ij=d²/4>0, uz y=1/b i ∫_0^∞ z^n exp(-z) dz=n!, slijedi
(1/ν)∫_0^∞ F_cross,ij dt ≤ (41/2)|a_i a_j|/(ν² D_ij³).
Eksponent geometrijskog preklapanja u vremenu daje konzervativni ukupni zakon d^-6, bez tvrdnje da je stvarna interakcija točno tog reda. Pri d=0 ova ograda nije primjenjiva; tada ostaje obična konvolucijska ograda.

## 3. Kapacitet i nastavak glatkoće
X=χ^-1(u-p), D=χ^1(u-p), F=χ^-1(R), x=X/ν, δ=.01, C=1-δ=.99. Iz GND11/A23, dok x<C, x'+δD≤M² x/(ν(C-x))+F/ν. Neka α=S/(6A²)>0 i s'=(A²/ν)b^-4, ∫s'=A²/(6ν²). Uz f(x)=α+(π/2)x/(C-x), g=1/f i G(x)=∫_0^x g, vrijedi dG(x(t))/dt ≤s'+g(x)F_cross/ν−δg(x)D. Za račun biramo konzervativni g*=1/(α+(11/7)x/(C-x)), π<22/7. g* pada, g*(0)=1/α. Ako je x(0)≤x0<c<C i
∫_(x0)^c g*(x) dx > B=A²/(6ν²)+(1/α)Σ_(i<j)(41/2)|a_i a_j|/(ν² D_ij³),
prvi dodir c proturječi integriranoj nejednakosti. Nadalje δg*(c)∫D≤B+∫_0^x0 g*≤B+x0/α. A23 daje ∫χ^1(p)≤πA/(4ν). Stoga ∫||∇u||∞<∞ i standardna H^m energija produljuje lokalno glatko rješenje preko svakog konačnog vremena. Fourierove norme χ^-1, χ^1 konačne su na glatkim H^m prefiksima (m>5/2). Jedinice: X,ν,a_i L²/T; M L/T; F L²/T²; D T^-1; s,G,B i omjeri bezdimenzijski. A=0 izostavljen iz razlomka (klasični mali podatak). Neovisna recenzija svih analitičkih premisa još nije provedena; ovo nije kriterij za proizvoljan u0.

## 4. Racionalna evaluacija
Dva jednako jaka bloka, a_i/ν=r≥0, α=1/12, x0=.001, c=.8. 4000 desnih Riemannovih pravokutnika za g*, svaki prema dolje na 10^-15. Donji kapacitet 1.371711130265093. Pet točnih racionalnih slučajeva:
|r|d/σ|B|rezerva|ishod|
|---:|---:|---:|---:|---|
|1.4|10|1.337524906667|+.034186223598|PASS|
|1.425|12|1.364456741898|+.007254388367|PASS|
|1.425|10|1.385720160000|−.014009029735|ne certificira|
|1.4|6|1.968065843621|−.596354713357|ne certificira|
|1.5|12|1.511863425926|−.140152295661|ne certificira|
Pozitivni drugi slučaj pokriva ukupni zbroj amplituda A/ν=2.85 za sve orijentacije, translacije, zajedničke širine, međusobni razmak ≥12σ i glatku solenoidalnu perturbaciju χ^-1(w0)≤.001ν. To nije tvrdnja da je stvarna χ^-1(u0)/ν=2.85 niti da je obitelj izvan svih poznatih kriterija. Negativni slučajevi su neuspjeh ovog dovoljnog uvjeta, ne protuprimjer regularnosti. Racionalna provjera ne dokazuje sama PDE premise.

## 5. Odvojene periodičke kontrole
Šest novih punih nelinearnih Fourier-Galerkin RK4 pokretanja, B=28, strogi 2/3 rez, T=.1. Orijentacije n1=e_z, n2=e_x ili (0,-.6,.8); druga kombinacija ν=.5. 96 krajnjih uzoraka uključujući početne i preklapanja. Referenca je točna toplinska evolucija istog konačnog periodičkog početnog polja. Na N64/dt=.005, r=1.4,d=10, ν=1, X(T)=.0253523545267, integral D (trapez)=.00786670504426. N32 dt .01→.005 max razlika zajedničkih X 4.0141e-9, ali rep .1658: slaba prostorna kontrola. N48→64 uz isti dt max razlika X 3.4454e-4; rep N48 .00139645, N64 4.58218e-7. Druga geometrija N40→64 pri dt=.01 ima X(T) .00818492→.00878406, rep .0244771→4.65166e-7. Nije potpuna konvergencija; nema periodizacijske ograde, intervalne DNS ili neposrednog mjerenja cross reziduala na R³. Ovi pokusi provjeravaju razvoj X na novim geometrijama, ne analitički zakon d^-6. Ne ovise o prethodnim simulacijama i ne ponavljaju ih.

## 6. Provenance i kontrolna točka
Main 74e24c928bc785fda87c10d1a2775b208453f6c6: GND22 integriran; #362 exact/Core 2/2 SUCCESS, #360 exact SUCCESS iz ranijeg zapisa, oba otvorena i trenutno mergeable=false pri čitanju. #365 NS lemma continuation SUCCESS, DRNAS zadatak još aktivan (48787572445); ne ponavljati. Pregledani STATUS, CORE-FLUID01, GND22, 25 otvorenih PR-ova, A23 diff i stvarni A23 ZIP (CRC, SHA256 7c36d65831a81c3f51cf2ca18fe984655a1e26b5b6f082c7b1b3f101090a0ed2 i checker ponovno izvršen); 2.6 Library izvadci S1/S2/S5/S6 i zasebni dokument 2.6. Puni 2.8 nije ponovno preuzet, nisu pregledani svi stari razgovori/mreže i nisu izvršeni svi moduli. Očuvati prethodne verzije, ne mijenjati CORE-FLUID02 niti GND22. Kontekst: Lei–Lin, CPAM 64 (2011) 1297–1304, DOI 10.1002/cpa.20361. Sljedeće: više komponenti različitih širina, preciznija Fourierova norma M s fazama, neovisna provjera analitičkih premisa i zaseban numerički cross-residual audit. Bez općeg R³ dokaza.
PDF DRNAS_Sinteza_2_8_A24_PAIR.pdf, SHA256 61070949829c5bc19bc1682ed388db68f383dc8169f630c44df0c8ba274c6e6b, 3 stranice vizualno pregledane; lokalni reprodukcijski ZIP DRNAS_FT30_A24_PAIR_reprodukcija.zip SHA256 01a904d7ac5dc97ea94e4272d06d69bf6c6ed594bae3a95d0aab7953a1e5bfef, CRC PASS. Binarni upis nije izvršen. Puni PDF 2.8 i izvorni 2.6 očuvani. Nova CI provjera pokreće egzaktne skalarne premise i zaseban homogeni Core model, ne verificira kontinuum.
