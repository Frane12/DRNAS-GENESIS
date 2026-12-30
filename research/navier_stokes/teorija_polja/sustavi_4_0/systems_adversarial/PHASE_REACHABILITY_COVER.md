# DRNAS — opći certifikati faznog razvoja na R³
30.12.2026. **Egzaktne implikacije iz punog NS reziduala. Globalna regularnost OTVORENA.** Nastavlja ROBUST_BASIN_REACHABILITY.md i EXHAUSTIVE_CERTIFICATE_COVER.md. Nisu potrebne nove fizičke rezerve.

## 1. Isti fizički sustav, cijela klasa, zajednički događaj
Koristimo njihove definicije U=||u||₂², Z=||∇u||₂², L=−Δ, N(w)=−Π[(w·∇)w], r=w_t+νLw−N(w). Na R³, ν>0. Test (I) daje zajedničko postojanje do T za sve članove početne klase i iste ograde
||u−w||₂≤D(t), ||∇(u−w)||₂²≤E(t).
D i E nisu pretpostavke o stvarnoj putanji, nego dokazani rezidualni enclosures. Ne mijenjamo referencu ili inicijalnu pogrešku tijekom intervala.

Zato egzaktno vrijedi
L_Z(t)=max(0,||∇w(t)||₂−√E(t)) ≤ √Z(u(t)) ≤ H_Z(t)=||∇w(t)||₂+√E(t).
Za kinetičku normu vrijede odgovarajuće dvije ograde s ||w||₂ i D. Za bilo koji fiksni ortogonalni Fourierov projektor P_B vrijede iste gradijentne ograde s ||∇P_B w||₂ (jer P_B komutira s ∇ i kontrakcija je u L²). Nikakva nova disipacija nije dodana.

**Zajednički fazni predikati (stroga margina):**
- H_Z(a)<L_Z(b): Z(b)>Z(a) kod svakog člana.
- H_Z(b)<L_Z(a): Z(b)<Z(a) kod svakog člana.
- a<b<c i L_Z(b)>max(H_Z(a),H_Z(c)): rast i pad između ovih vremena, unutarnji maksimum na (a,c), za svakog člana. Ne slijedi jedinstven maksimum, monotonost ni isto vrijeme maksimuma.
- L_Z(0)>0 i L_Z(b)>2^(J/2)H_Z(0): svaki je član prešao barem J uzastopnih dvostrukih razina svoje početne enstrofije do b. Ako još sup_{0≤t≤a} H_Z(t)<2^(J/2)L_Z(0), prvi prolaz J-te razine nalazi se u (a,b). Nisu nametnute skale ili kasniji povrati.
- Test (II) daje ulazak cijele klase u sigurni bazen. Alternativno, dovoljno je da Test (I) potvrdi glatki prefiks dulji od T_B(U_max), gdje U_max=(||w(0)||₂+d)², a T_B je prethodno dokazana energetska satnica. To ne podrazumijeva da (I) prolazi za proizvoljan T.

## 2. Obuhvatnost svih strogih događaja na konačnom glatkom prefiksu
Neka je T>0 racionalan. Prostor putanja Y=C([0,T];H¹_σ) s uniformnom H¹ normom. Neka je O bilo koji otvoren skup u Y (npr. strogi predikati gore s fiksnim vremenima, konačni zbrojevi ili maksimumi kontinuiranih H¹ funkcionala). Definiramo A(T,O)={u₀∈X: T<T_max(u₀), Sν(·)u₀|_[0,T]∈O}. 

**Tvrdnja.** A(T,O) je unija klasa s konačnim opisom reference iz EXHAUSTIVE_CERTIFICATE_COVER.md, koje prolaze Test (I) i čija cijela uniformna H¹ cijev oko w leži u O. Nije potreban Test (II). Uzimamo vanjski radijus √(D(T)²+E(T)), tako da cijela cijev obuhvati sve stvarne putanje iz klase.
- Dovoljan smjer: Test (I) dokazuje egzistenciju, a cijev dokazuje događaj.
- Nužan smjer: za svaki u₀∈A(T,O) stvarni glatki prefiks ima pozitivni topološki radijus sadržavanja u O. Aproksimacija njegova prefiksa afino-vremenskim racionalnim referencama iz prethodnog teorema daje sup H^s pogrešku→0, puni L² rezidual→0 uniformno gotovo svuda, D(T),√E(T)→0. Zbog otvorenosti O, od dovoljno finog konačnog opisa i cijela cijev leži u O. Test (I) tada prolazi. Kao i prije, ovaj argument dokazuje egzistenciju opisa, a ne efektivnu provjerljivost nekog proizvoljnog O.
- Za neracionalni rez može se odabrati racionalna dulja glatka granica te koristiti kontinuiranu restrikciju na prvotni interval. Događaji s nužnom marginom ostaju obuhvaćeni.
- Ako je početna familija kompaktna i svi članovi imaju definiran isti strogi događaj, konačno mnogo ovih klasa pokriva familiju. Ako predikat nije strog, ili stvarni razvoj nije regularan do T, takvo pokriće ne slijedi.

Time nije klasificirana samo regularnost: svaki strogi konačnovremenski događaj koji stvarno nastaje na glatkom prefiksu ima neku certifikabilnu robusnu klasu. Različite klase mogu imati različite događaje (ili više njih). Dobivena je topološka obuhvatnost, ne tvrdnja da su sve putanje predvidive jednom malom skupinom opažanja. Neodlučeni predikat nije negacija predikata.

## 3. Analitički puni rezidual: nenulte obitelji rasta i pada na R³
Ovdje je analitički primjer egzistencije strogog certifikata, ne numerički 3DNS test niti ekstrapolacija periodičke simulacije. Za f∈C_c^∞ solenoidalno, f≠0, uzmi v=N(f)−νLf i punu referencu w=f+tv. Leray je uključen na cijelom R³; v je u svakom konačnom H^m. Egzaktno
r(t)=t[νLv−DN(f)[v]]−t²N(v).
Neka C=||νLv−DN(f)[v]||₂+||N(v)||₂; tada ρ(t)≤Ct za 0≤t≤1. Nema Galerkinova odrezivanja. Neka b*,B* budu konačne gornje ograde referentnih b,B na [0,1], npr. iz normi f,v i trokuta.
Za 0<T≤1 i d=e=T², imamo
D(T)≤d_* T², d_*=exp(b*)(1+C/2),
√E(T)≤e_*T^(3/2), e_*=exp(B*)sqrt(1+2C²/(3ν)).
Test (I) prolazi čim K(d_* e_*)^(1/2)T^(7/4)<ν/2.

Stavimo F₀=||∇f||₂>0, V₁=||∇v||₂, σ=⟨Lf,v⟩=P(f)−ν||Lf||₂²; to je polovica Z′(0). Puni normirani kvadrat reference glasi ||∇w(T)||₂²=F₀²+2σT+V₁²T².
- Ako σ>0, ||∇w(T)||₂−F₀≥cT, c=2σ/(2F₀+V₁), T≤1.
- Ako σ<0, za V₁²T≤|σ|, F₀−||∇w(T)||₂≥cT, c=|σ|/(2F₀).

U oba slučaja izaberemo i T<(c/(e_*+1))², T²<min(F₀,||f||₂)/2. Time e+√E(T)<cT, odnosno prolazi strogi fazni test iz §1. Sve su veličine zadane samo iz početnog f i punog prostornog operatora. Budući da su konstante konačne, takav pozitivan racionalan T postoji. Ako želimo konačni racionalni opis reference, primijenimo gustu aproksimaciju uz strogu marginu. Nije potrebna pretpostavka glatkoće kroz proizvoljno dug T.

**Stvarni ulazi s oba predznaka pri svakom fiksnom ν.** Koristimo periodički polinom samo za kreiranje kompaktnog početnog polja, ne za nastavak putanje. Neka na pomoćnoj 2π periodičkoj ćeliji
g(y,z)=(sin y−sin z cos y,sin z,0).
On je curl A, A=(−cos z,0,−cos y−sin z sin y). Za volumenski srednju periodičku normu, direktno:
||Lg||₂²=3, P(g)=−⟨Lg,(g·∇)g⟩=1/4.
Napose ∂z g₁=−cos z cos y, ∂z g₂=cos z, ∂y g₁=cos y+sin z sin y, a periodički srednji kubični član −(∂z g₁)(∂z g₂)(∂y g₁) je 1/4.

Neka χ_R bude glatki produkt jednodimenzionalnih rezova koji je 1 na [−R,R]³ i 0 izvan [−R−1,R+1]³, s prvih tri derivacije uniformno omeđenima u R. Za R=2πm i λ=24ν definiramo f_R=λ curl(χ_R A)∈C_c^∞(R³). Na unutarnjoj kocki f_R=λg točno. Apsolutne granične doprinose P(f_R) i ||Lf_R||₂² omeđuju uniformne konstante puta O(R²) iz volumena ljuske. Za P koristi lokalni egzaktni oblik −∫∂_k f_i ∂_k f_j ∂_j f_i; Lerayeva projekcija ne mijenja sparivanje s Lf. Stoga
σ(f_R)=(2R)³(λ³/4−3νλ²)+O(R²)=(2R)³ 3νλ²+O(R²)>0
za svaki dovoljno veliki cijeli m. Za −f_R, P mijenja predznak, A ostaje isti; σ(−f_R)<0 za dovoljno veliki m. Fiksni ν nije mijenjan između konfiguracija. Napad s linearnim jetom stoga daje dvije nenulte otvorene R³ klase s dokazano različitim razvojnim predznakom na nekom zajedničkom dovoljno kratkom T. Nijedna tvrdnja o njihovu kasnijem globalnom postojanju nije izvedena.

**UNKNOWN kontrola.** Isti pozitivan f_R skaliraj s α=ν||Lf_R||₂²/P(f_R)>0, tako da σ(αf_R)=0 egzaktno. Prvi izvod stoga ne odlučuje kasniji razvoj. Uz w=f+tv, d=T² i e=(1+V₁)T, Test (I) i dalje prolazi za dovoljno mali T, ali nijedan od dva stroga endpoint testa rasta/pada ne prolazi: ||∇w(T)||₂ leži između F₀−V₁T i F₀+V₁T, a e>V₁T. Cijev uključuje neodlučeni predznak. Ova kontrola nije proglašena ni singularnom ni stabilnom. Za daljnju klasifikaciju potreban je oštriji rez ili viši jet. 

## 4. Opća prepreka kompaktiranju početnih konfiguracija
Neka je f nenulto kompaktno glatko solenoidalno polje. Za dovoljno veliki n, u_n=[f(x−ne₁)+f(x+ne₁)]/√2 ima točno isti U i Z kao f zbog disjunktnih nosača. Svaka translacija i svaka fiksna kugla za dovoljno veliki n mogu zahvatiti najviše jedan nosač. Najmanje pola U izmiče iz bilo koje takve kugle. Nema jako L² konvergentnog podniza, čak nakon proizvoljnog centriranja; fiksna prostorna normalizacija ℓ=√(U/Z) to ne mijenja. To ne pokazuje buduću singularnost. Pokazuje da početno normiranje ne smije sakriti prostorno cijepanje. Uz pomake, repove frekvencije i deformaciju oblika, ono je nužan dio svake opće kompaktnosne redukcije.

## 5. Granice zaključka, odnos prema ranijem radu
A posteriori verifikacija glatkog prefiksa i robusnost nisu novi opći principi: vidi Chernyshenko–Constantin–Robinson–Titi, https://arxiv.org/abs/math/0607181, i Dashti–Robinson, https://arxiv.org/abs/math/0701341 (periodički okvir tih radova). Ovdje su specifični R³ rezidualni proračun i strogi fazni predikati u DRNAS rječniku. Ne iznosi se tvrdnja o literaturnoj novosti. Nema izvršenog intervalskog programa za ove analitičke primjere niti tvrdnje o numeričkoj konvergenciji. Neovisna provjera dobrodošla.

Pokrov strogih događaja je egzaktan na svakom regularnom prefiksu. Ostaje ključno nedokazano univerzalno ograničenje cijele fizičke povijesti koje bi spriječilo bijeg iz svake regularne klase prije ulaska u sigurni bazen. ¾D₃ netaknuto.
