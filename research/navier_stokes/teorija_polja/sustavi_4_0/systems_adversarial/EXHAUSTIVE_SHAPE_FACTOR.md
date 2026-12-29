# DRNAS — faktorizacija svih skalarno dopuštenih povijesti i eliminacija fiksnog oblika
29.12.2026. **Egzaktne transformacije, nužni kriteriji, zasebno isključena klasa. Globalna regularnost OTVORENA.**

## 1. Beskonačna familija idealnih apstraktnih singularnosti, bez pretpostavljenog eksponenta

Na R³, fiksiraj ν>0 i proizvoljni pozitivan C¹ profil Z(t), 0≤t<T<∞, takav da Z(t)→∞, ∫₀ᵀ Z<∞. Izaberi U₀≥2ν∫₀ᵀ Z, postavi
U(t)=U₀−2ν∫₀ᵗZ(s)ds>0 za t<T, a(t)=√U(t), ℓ(t)=√(U(t)/Z(t)).
Uzmi proizvoljni glatki brzo opadajući solenoidalni v₀ na R³ s ||v₀||₂=||∇v₀||₂=1 (dostižno amplitudnim i prostornim skaliranjem nenultog profila). Polje
u(x,t)=a(t)ℓ(t)^(−3/2)v₀((x−X(t))/ℓ(t))
ima egzaktno U=||u||², Z=||∇u||², ∇·u=0 i U'=−2νZ. Tako se može konstruirati neiscrpno mnogo singularnih matematičkih povijesti koje poštuju kinetičku bilancu, za proizvoljan Z(t), uključujući nejednolike brzine i ponovne aktivacije. One **nisu** automatski rješenja NS. Pritom ℓ→0, i dopuštene su obje grane U*>0 i U*=0.

Primjeri za stres-test, ne pretpostavljeni oblik dokaza: Z∼(T−t)^(-p), 0<p<1; integrabilni logaritamski rub Z∼[(T−t)log²(1/(T−t))]^(-1); pozitivni oscilatorni multiplikatori omeđeni odozgo i odozdo. Parametrizacija iznad obuhvaća i funkcije izvan svih tih obitelji. Samo integrabilnost energije i divergencija Z ne odlučuju ostvarivost.

## 2. Egzaktno normaliziranje svakog dopuštenog stvarnog polja

Neka je u glatko rješenje na R³ s dovoljnim opadanjem i prostornom težinom za generator dilatacije u L², na nekom regularnom prefiksu s U,Z>0. Za proizvoljnu C¹ prostornu translaciju X(t) definiraj

u(x,t)=a(t)ℓ(t)^(−3/2)v(y,τ), y=(x−X(t))/ℓ,
τ'=ν/ℓ², a(τ)=a₀e^(−τ), R=a/(ν√ℓ).

Ovo nije ansatz fiksnog oblika: v je stvarno potpuno promjenjivo normalizirano polje, ||v||₂=||∇v||₂=1 i div v=0. L=−Δ, N(v)=−Π[(v·∇)v], generator dilatacije Dv=(3/2+y·∇)v. Označi A=||Lv||², P=⟨Lv,N(v)⟩, α=∂τ log ℓ, b=X_τ/ℓ.
Iz energetske jednakosti i pune Lerayeve jednadžbe, bez aproksimacije, slijedi

v_τ=−(L−1)v+R N(v)+α Dv+b·∇v.

L² identiteti: ⟨v,Dv⟩=0, ⟨Lv,Dv⟩=1, ⟨Lv,∂ᵢv⟩=0. Prvi generator je antisimetričan, drugi se dobiva deriviranjem ||∇[e^(3s/2)v(e^s·)]||²=e^(2s), treći translacijskom simetrijom.
Deriviraj ||∇v||²=1:

α=A−1−RP.

Definiraj oba tangentna izvora na presjeku jedinične energije i enstrofije:
F_ν(v)=−(L−1)v+(A−1)Dv,
F_N(v)=N(v)−P Dv.
Za oba vrijedi ⟨v,F⟩=⟨Lv,F⟩=0. To nije ortogonalna projekcija, nego egzaktno uklanjanje normirane amplitudno-dilatacijske komponente.

**Zatvoreni oblik pune evolucije, s otvorenim globalnim ponašanjem:**

v_τ=F_ν(v)+R F_N(v)+b·∇v,
(ln R)_τ=(RP−A−1)/2,
(ln ℓ)_τ=A−1−RP,
(ln Z)_τ=2(RP−A),
dt/dτ=ℓ²/ν.

Za bilo koju dovoljno glatku solenoidalnu putanju u tim normiranim varijablama koja zadovoljava sva navedena pravila vrijedi i obrnuto: rekonstrukcija a, ℓ, X i t daje izvorni NS na intervalu na kojem su pozitivni i transformacije regularne. Nije dovoljan samo skalarni dio. Na neponderiranim Hˢ poljima treba zasebno opravdati slabi generator D i granični prijelaz; ovdje ne tvrdimo da svaka H¹ evolucija ima traženi prostorni moment.

Za idealnu sintetičku povijest iz §1 eventualno se može zahtijevati i skalarna kompatibilnost α=A−1−RP. Preostali rezidual punog v_τ ipak ostaje zaseban obvezan uvjet; proizvoljan skalarni rast ne proizvodi rješenje.

## 3. Nužni globalni filter stvarne singularnosti

R⁴=UZ/ν⁴, ||u||₃=νR||v||₃≤CνR, jer su ||v||₂=||∇v||₂=1. Stoga bi ograda R na jednom konačnom glatkom prefiksu do navodne prve singularnosti isključila singularnost po poznatom endpoint kriteriju Escauriaza–Seregin–Šverák (2003, [izvorni rad](https://iopscience.iop.org/article/10.1070/RM2003v058n02ABEH000609)). Ovo vrijedi neovisno o prostornoj težini, sama algebra normi i interpolacija traže H¹.

Dakle stvarna singularna povijest na R³ mora imati limsup R=∞ (i limsup UZ=∞), unatoč konačnoj ∫νZ. Ovo je postojeći kriterij prepisan u egzaktni sat, ne novi globalni dokaz. Primjerice, ako U*=0 i Z∼(T−t)^(-p), 0<p<1, onda UZ∼(T−t)^(1−2p); p≤1/2 otpada na temelju ove provjere, dok p>1/2 nije njome isključen. U*=0, logaritamske korekcije i povijesti bez pravilnog eksponenta treba testirati istim R, ne fiksnim p.

## 4. Egzaktno isključenje svih fiksnih Schwartzovih oblika do singularnosti, čak i uz translacije i proizvoljna skaliranja

Ovdje dodatno pretpostavljamo da je v(τ) konstantan profil v₀∈S(R³), normaliziran kao gore. U translacijskom prostoru T_v=span{∂ᵢv} neka Q_v bude ortogonalni projektor na komplement, definiran i ako se baza degenerira. Za f_ν=Q_v F_ν, f_N=Q_v F_N, zamrznuti oblik je dopušten samo ako

f_ν+R(τ) f_N=0 za svako τ.

* Ako su f_ν,f_N nezavisni, nikakva pozitivna funkcija R ne može zadovoljiti ovaj zakon. Ako f_N≠0, egzaktna preostala norma je odozdo barem ||f_ν−⟨f_ν,f_N⟩f_N/||f_N||²||; to je stvarni nulti-test, a ne kriterij iz numeričkog praga.
* Ako f_N≠0 i jednadžba uopće vrijedi, prisiljava R na jednu te istu konstantu. Tada R_τ=0 nalaže RP=A+1, α=−2, a=a₀e^(−τ), ℓ=ℓ₀e^(−2τ), pa t→T*=ℓ₀²/(4ν). To je upravo energetska-amplitudna struktura samosličnog kolapsa u kojem U→0. No bounded R ga egzaktno odbacuje po §3; klasični beztranslacijski samoslični slučaj također obuhvaća Nečas–Růžička–Šverák (1996) [izvorni rad](https://projecteuclid.org/journals/acta-mathematica/volume-176/issue-2/On-Lerays-self-similar-solutions-of-the-Navier-Stokes-equations/10.1007/BF02551584.pdf), L³ profil. Ne proglašavamo originalnost tog poznatog isključenja.
* Ako f_N=0, f_ν≠0, jednadžba je nemoguća za sve R.
* Preostaje iznimka f_ν=f_N=0. Za Schwartzove profile ona ne proizvodi singularni kolaps, kako slijedi.

### Izvod iznimne grane

C=A−1>0, jer jednakost A=1 u Cauchyju bi dala Lv=v, a L² Fourierova funkcija s podrškom na sferi mjere nula je nula, protiv normiranja. f_ν=0 nalaže
(L−1)v=C Dv−β·∇v za stalni β∈R³.
Fourierov D je −3/2−ξ·∇ξ (konvencija e^(−ix·ξ)); uz ξ=rω radijalna jednadžba daje
v̂(rω)=r^(1/C−3/2) exp(−r²/(2C)) exp(−i r β·ω/C) Ψ(ω).
Predznak faze ovisi o konvenciji za β i ne utječe na zaključak. Uklonimo fazu i Gaussov faktor blizu r=0. Preostala funkcija glatka je i egzaktno homogena. Ako je nenulta, stupanj mora biti nenegativan cijeli m: inače Taylorova ekspanzija u nuli duž smjera u kojem Ψ≠0 proturječi nenultoj homogenosti. Za cijeli m Taylorov homogeni polinom reda m jednak je toj funkciji. Stoga v mora biti vektorski polinom puta Gaussova funkcija, do prostorne translacije.

S druge strane f_N=0 daje N(v)=P Dv+γ·∇v s konstantnim γ. Dakle i N(v) je polinom puta isti Gaussov faktor. Uzmimo curl: curl N(v)=−curl[(v·∇)v], budući da Lerayeva projekcija uklanja gradijent. Desna strana je polinom puta **kvadrat** Gaussova faktora, a lijeva polinom puta izvorni Gaussov faktor. Dijeljenje pozitivnim izvornim faktorom daje polinom jednak polinomu puta strogo opadajući Gauss; uzduž svake zrake prema beskonačnosti to nalaže nulti polinom. Dakle curl N(v)=0. Uz div N(v)=0 i N(v)∈L², Fourierova projekcija nalaže N(v)=0. Slijedi P=0 i α=C>0: skala se širi, R pada i nema koncentracijskog kolapsa.

Zaključak: svaka potencijalna singularna (nefrosirana) R³ putanja s fiksnim Schwartzovim normaliziranim oblikom i proizvoljnom prostornom translacijom otpada. Ovo ne pokriva proizvoljno vremenski promjenjive v, proizvoljne rotacije oblika ni opće ne-Schwartzove profile u iznimnoj grani.

## 5. Još jači jednostavan fizikalan paritetni filter

Ako je v paran pod centralnom refleksijom v(−y)=v(y), tada su Lv i Dv parni, N(v) neparan (Leray čuva paritet), pa P=0. Za svako takvo trenutno stanje (čak promjenjivo) α=A−1≥0; dok se taj paritet održava, ℓ ne može padati, Z ne može rasti. Pri fiksnom parnom obliku direktno
⟨r,Dv⟩=ν/ℓ²−(ℓ'/ℓ)||Dv||²
za reskalirani fizički rezidual r=(ν/ℓ²)(L−1)v−(ℓ'/ℓ)Dv−(X'/ℓ)·∇v−aℓ^(-5/2)N(v). Za ℓ'≤0 desna strana je strogo pozitivna. To odbacuje sve skalarno energetski dopuštene koncentracijske povijesti na toj parnoj obitelji, bez ikakve pretpostavke p ili trajanja. Naravno, paritet početnog stanja uopće nije jamstvo da se paritet stvarne NS evolucije održava: nelinearni operator može odmah generirati neparni sektor. Ne odbacujemo te stvarne evolucije.

## 6. Neiscrpna selekcija putanja — što ostaje

Egzaktna faktorizacija dopušta svaku dovoljno glatku ponderiranu povijest v i svaku pozitivnu vrijednost R koja slijedi puni sustav iz §2. Singularni kandidat mora istodobno imati neograničen R, neograničen Z, konačno fizičko vrijeme ∫ℓ²/ν dτ, energijsku jednakost i egzaktno nulti zajednički rezidual. To obuhvaća i konačan i beskonačan τ*, bez pretpostavljanja krajnjeg U.

Na rastućem R, iz projekcije punog shape zakona slijedi
||Q_v F_N||≤[||Q_v v_τ||+||Q_v F_ν||]/R.
To je nužni uvjet da oblik može ostati spor dok R raste. Ne tvrdi se da su v_τ, F_ν ograničeni, niti da F_N mora biti velik. Upravo ta zajednička dinamika (posebno moguća brza obnova i bijeg geometrije kroz skale) ostaje otvorena. Ne proglašavati da je opće beskonačno stablo iscrpljeno. Ni finitno mnogo kandidata ni zatvaranje fiksne klase ne daju globalnu regularnost. Bez trošenja dodatne disipacije. ¾D₃ netaknuto.
