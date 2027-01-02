# FIZIKA FIRST: kritična sinkronizacija koncentracije i geometrije

Nastavak 35f00cc705185b990e944e9f0b038c1702bcdaf0 i
DRNAS_Kriticna_koncentracija(1).pdf. Puna neforsirana NS na R³, ν>0,
glatki prefiksi jednog netrivijalnog konačno energetskog toka.
**PASS:** potpisani eigenvalue deficit, egzaktni preostali kvadrat,
sinkronizacija na kritičnom energetskom stropu, kompaktni granični
kompatibilni ekstremal i njegov dodatni Fourierov uvjet.
**OPEN:** isključiti takav ekstremal i, neovisno, dokazati strop y.
¾D₃ netaknuto. Nema novog numeričkog DNS pokusa u ovom analitičkom koraku.

## 1. Potpisana cijena relativnih eigenvalues, bez umjetnih osi

a=|S|, Z=∫a², I=∫a³, C=I^(2/3)/Z. Prostorna mjera dπ=a³ dx/I.
λ₁≤λ₂≤λ₃, tr S=0. Stavimo h=λ₂/a na {a>0}; |h|≤1/√6.
Iz λ₁λ₃=λ₂²−a²/2 slijedi egzaktno
  η=−3√6 ∫det S/I =3√6 E_π[h/2−h³].
Neka p_±=π{±h>0}, C_{2±}=||(λ₂)_±||₃²/Z,
r_±=C_{2±}/C∈[0,1/6].
E_π[h_±³]=r_±^(3/2), E_π[h_+]≤p_+^(2/3)√r_+,
E_π[h_-]≥6 E_π[h_-³]. Zadržavajući negativni znak:
 η≤3√6 [(p_+^(2/3)/2)√r_+−r_+^(3/2)−2r_-^(3/2)].
U jednostavnijoj formi (p_+≤1, zanemarujući negativni dio):
 η_+²≤(27/2)r_+(1−2r_+)² ≤1.
To je oštrije od min{1,27r_+/2}. Maksimum se dostiže tek kod
r_+=1/6, p_+=1, r_-=0. Ovo je mjera slijeda s dvije pozitivne
vlastite vrijednosti, ne udio energije. Za η→1 nužno su
p_+→1, r_+→1/6, r_-→0, i h→1/√6 u π-mjeri.
Nema dodatne podjele vlastitih linija pri degeneraciji.

## 2. Sačuvaj preostali kvadrat optimizacije

Neka P=||∇S||₂², b=P/(C²Z), w=ν√(C/Z),
M=2νZ, dμ=M dt, B_dd=K_dd^-4, Γ_dd=54 B_dd.
K_dd je kompatibilna GN konstanta iz prethodnog rada.
Egzaktni globalni strain račun:
 (log Z)′=(CM/ν²)[2ηw/(3√6)−bw²].
Umjesto odbacivanja razlike do maksimuma, definiraj
 w_* = η_+/(3√6 b),
 W = b(w−w_*)² + 2η_- w/(3√6) ≥0,
 φ = η_+² B_dd/b ∈[0,1].
Tada egzaktno
  (log Z)′=(CM/ν²)[φ/Γ_dd−W].
W je dimenzijski bezdimenzionalni gubitak u optimizaciji baš jedne
potpisane jednadžbe, nije dodatna disipacija niti brzina C′.
Na svakom intervalu [a,b_t] točno
 ∫ φ C dμ = Γ_dd ν² log(Z(b_t)/Z(a)) + Γ_dd ∫ W C dμ.
Za udvostručenje prvi član je Γ_dd ν² log 2, korišten jedanput.
Ovdje je φ=F_exact/θ_dd iz prethodnog rada; integrali se ne zbrajaju.

## 3. Sinkronizirani kritični deficit

Pretpostavi eventualnu singularnost u T<∞. r=E−E*, E*=lim E(t),
s=log(r₀/r), y=rC/ν², x=rZ/ν⁴, w²=y/x.
x≥L=1728 B_dd³ iz standardne optimizacije Z′≤Z³/(864 B_dd³ ν³).
Na logaritamskom energetskom satu egzaktno
 (log Z)_s = y φ/Γ_dd−yW,
 x_s = (2η/(3√6)) y^(3/2) √x−b y²−x.
Alternativna egzaktna forma:
 x_s=−(√x−η y^(3/2)/(3√6))² + η² y³/54−b y².
Druga jednadžba nije dodatni kvadrat energije, već ista prva jednadžba
u koordinati x.

Ako na repu y≤A konačno, pozitivna proizvodnja daje
2(√x)_s+√x≤2 A^(3/2)/(3√6),
pa x≤U=max{x(s₀),2A³/27}.
Na bilo kojem bloku [s,s+l] definiraj ne-negativni zajednički deficit
 D_A = 1−(y/A)φ+(Γ_dd/A)yW.
Pošto (log Z)_s=1+(log x)_s,
 ∫_s^(s+l) D_A dσ
 = l(1−Γ_dd/A) − (Γ_dd/A) log[x(s+l)/x(s)]
 ≤ l(1−Γ_dd/A) + (Γ_dd/A)log(U/L).
Ovo je egzaktno i ne pretpostavlja monotone rekorde ni pojedinačne
velike pomake; blok je na istom fluidu u logaritamskom energetskom satu.

A<Γ_dd daje kontradikciju na dugom bloku.
Ako A=Γ_dd točno na cijelom repu, onda ∫D_A ds<∞.
Na zajedničkom nizu s_n→∞ izvan izuzetaka možemo uzeti D_A(s_n)→0.
Istodobno nužno
 y→Γ_dd, φ→1, η_+→1, b→B_dd, W→0,
 w→1/(3√6 B_dd), x→2916 B_dd³.
Jer svi dijelovi D_A su nenegativni, y/A∈[0,1], φ∈[0,1],
a yW→0 i y→Γ_dd>0.
Uz to chi_a≥θ_dd−o(1) (b≥B/chi_a); ne tvrdi se chi_a→1.
Sve to mora vrijediti na ISTIM vremenima, ne na odabranim
odvojenim optimumima.
Pri kapu malo iznad kritičnog A=Γ_dd(1+ε), srednji zajednički
deficit ograničen je ε/(1+ε) plus rub O(1/l). Markov na D_A
kvantificira udio istog bloka na kojem sve navedene nužne
veličine moraju biti bliske optimumu.

Ovo je uvjet na konkretni konačni strop A. Ne pretpostavljamo da je
njegova vrijednost dokazana. Ako je samo limsup y≤Γ_dd, može se na
repovima uzimati A=Γ_dd(1+ε) i dijagonalno izabrati sve dulje
blokove (U ostaje uniforman jer y je eventualno omeđen).
Istodobna sekvencijalna nužnost slijedi i u tom slučaju, ali
konačnost integralnog deficita za A=Γ_dd ne slijedi bez repnog stropa.

## 4. Kritični granični stvarni strain, ne apstraktni optimizator

Na nizu iz §3 normiraj strain S(t_n) amplitudom i prostornom skalom
tako da ||Q_n||₂=||∇Q_n||₂=1. Translacija dopuštena, neovisna
relokacija samo u dokazu kompaktnosti, ne resetira fizičku povijest.
b→B_dd znači ||Q_n||₃→K_dd, jer GN omjer = b^-1/4.
Primijeni isti argument ne-nestajanja, Rellich, Brezis–Lieb i
strogu konveksnost iz prethodnog dokaza, ali unutar zatvorenog X
(double-div Q=0, simetričan trace-free) s konstantom K_dd
za limit i ostatak. Dobivamo jako H¹ i L³ konvergentan podniz
prema Q∈X, ||Q||₂=||∇Q||₂=1, ||Q||₃=K_dd.
Dodatno svaki Q_n je stvarni incompressible strain pa limit pripada
zatvorenom Fourierovu podprostoru stvarnih strain polja Y:
  Qhat(k)=sym(k⊗v(k)), v(k)⊥k, k≠0 (faktor i apsorbiran u v).
Y je zatvoren u H¹; ampliciranje i prostorna skaliranja čuvaju Y.
Q se može realizirati kao homogeni Sobolevljev strain, ali
nije dokazano da pripadni velocity limit ima konačnu L² energiju.
Ne povećavamo obuhvat PDE tvrdnji zbog te granice.
Jaka L³ konvergencija i kontinuitet determinante daju η(Q)=1.
Dakle skoro svuda gdje Q≠0, Q ima vlastite vrijednosti
  (−2a/√6,a/√6,a/√6), a=|Q|.
Kompatibilni GN ekstremal mora u isto vrijeme imati točno
maksimalnu determinantu s povoljnim predznakom.
Ne tvrdimo da takav ekstremal ne postoji; to je znatno oštrija
statička nužnost od zasebnog zahtjeva na svaku veličinu.

Još jedna nužna karika iz Euler–Lagrangea.
Budući Q maksimizira GN u X, s obje norme 1, uz I₃=∫|Q|³:
  (−Δ+1)Q=(2/I₃) Π_X(|Q|Q).
Za k≠0, n=k/|k|, X(k) je podprostor traceless simetričnih matrica
s nᵀQ n=0; u okviru n=e₃ ima dimenziju 4.
Y(k) je dvodimenzionalni shear podprostor (Q₁₃,Q₂₃).
Ortogonalan ostatak X(k)∖Y(k) je dvodimenzionalni TT podprostor:
simetrična traceless matrica u ravnini n⊥, bez komponente uz n.
Lijeva strana leži u Y(k), pa
  Π_TT(k) Fourier[|Q|Q](k)=0 a.e. k≠0.
Pri uniaxial jednakosti Q²=(a²/3)I−(a/√6)Q, dakle isto
 Π_TT(k) Fourier[Q²](k)=0.
Kako |Q|Q∈L¹, Fourier je kontinuiran, a Π_TT kontinuiran u smjeru k.
Pusti k→0 uz svaki n; Π_TT(n)∫|Q|Q=0 za svaki n.
Srednji traceless simetrični tenzor mora biti nula (TT uvjeti za tri
koordinatne i njihove kose smjerove uklanjaju sve komponente).
Zato dodatno nužno
 ∫ |Q|Q=0, ∫Q²=I/3 (||Q||₂²=1).
Ovo je globalna izotropija drugog momenta graničnog strain tenzora,
mada sam lokalni strain ima izrazito anizotropnu konfiguraciju.
Nije kontradikcija sama po sebi.

Ako se dokaže nepostojanje ekstremala koji zadovoljava sva svojstva
u §4, slijedi stroža kritična zabrana limsup y≤Γ_dd.
I dalje treba neovisno ograničiti y ili njegov potpisani prosjek
na stvarnoj punoj evoluciji; izolirani statički ekstremal nije dokaz
globalne regularnosti.

## 5. NEMESIS: sljedeća stvarna kontrola

Na originalnim K5 putanjama mjeriti p_±, r_±, η, b, w, w_*, W,
φ i H_a/χ_a u istim native čvorovima. Na svakom stvarnom rekordu
zatvoriti jednakost iz §2 s vremenskom kvadraturom; za PDF-ove
periodičke prostorne prosjeke ne primjenjivati R³ konstantu K_dd
bez ispravne domenske procjene. Izravno je W algebraički nenegativan
i na torusu, ali prag je R³. Ne procjenjivati nepoznati E* kao da
je stvarna buduća vrijednost dostupna. Nema dodatnog log 2 ili
disipacijskog troška. GLOBAL REGULARITY OPEN.
