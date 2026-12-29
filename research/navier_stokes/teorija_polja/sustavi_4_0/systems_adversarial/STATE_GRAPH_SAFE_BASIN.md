# DRNAS — globalni graf stanja i egzaktni sigurni bazen
29.12.2026. **Klasifikacija svakog početnog stanja, dokaziva dinamika jedne otvorene klase, konačni horizont kriterija. Globalna regularnost OTVORENA.**

## 1. Svi početni uvjeti, bez gubitka informacije

Fiksiraj ν>0, neforsirani R³ NS i X=H^s_σ(R³), s>5/2, gdje je solenoidalni podprostor H^s i norma problema fiksirana. Ako se želi strogo Clay glatko brzo opadajuće početno polje, presjeći X s tom klasom; nemiješati klase regularnosti. U₀=||u₀||₂², Z₀=||∇u₀||₂². Za svako u₀∈X lokalna teorija daje jedinstvenu maksimalnu jaku putanju s vremenom T_max(u₀)>0. Puna evolucija Sν(t) dostupna je samo dok t<T_max; ne pretpostavljamo njezinu globalnost.
Sν(0)u₀=u₀, Sν(t+s)u₀=Sν(t)Sν(s)u₀ na zajedničkom području definicije (autonomnost i jedinstvenost). 

Prostor stanja može se kodirati potpunim nizom koeficijenata u prebrojivoj solenoidalnoj Hilbertovoj bazi H^s. Niz je podatak, ne konačan popis omjera. Za nenulto polje točna bijektivna faktorizacija je u=a ℓ^(-3/2)v(·/ℓ), a=√U, ℓ=√(U/Z)>0, ||v||₂=||∇v||₂=1. Ta faktorizacija zadržava sve prostorne faze; nulto polje zasebno. Dopušteni graf Gν={(u₀,t,Sν(t)u₀):u₀∈X,0≤t<T_max(u₀)} je matematički objekt koji treba klasificirati; proizvoljne trojke scalarnih stanja nisu graf NS evolucije. 

Za svaku C⊂X definiramo klase dosegljivosti Sν(t)C samo za članove s T_max>t. U dokazima se mora izričito ograničiti i vrijeme postojanja, ne zanemariti članove koji se možda ne mogu nastaviti. Dvije konfiguracije s istim trenutnim skalarnim dijagnostikama ne moraju imati jednaku budućnost.

## 2. Egzaktni sigurni bazen — univerzalna forward invariance

Na R³ fiksiraj važeću Sobolevljevu konstantu C_S za ||f||₆≤C_S||∇f||₂ (primijenjenu i vektorski/tensorski na modul uz gradijentsku nejednakost). K=C_S^(3/2). Ne tražimo optimalnost konstante. Pišemo U=||u||², Z=||∇u||², A=||Lu||², L=−Δ.

Qo(h)=ν||∇h||²+⟨h,S(u)h⟩ za solenoidalno h. Integracijom po dijelovima i Hölderom:
|⟨h,S(u)h⟩|=|−∫u·(h·∇)h|≤||u||₃||h||₆||∇h||₂≤K(UZ)^(1/4)||∇h||².
Ovdje ||u||₃≤||u||₂^(1/2)||u||₆^(1/2). Zato
Q_u(h)≥[ν−K(UZ)^(1/4)]||∇h||².
Posebno ovo je zajednička stvarna reakcija na **svaku** solenoidalnu perturbaciju, ne samo na gradijente ili odabrane faze.

Za stvarno h_i=∂ᵢu (isti prevodivi operator), Z'=−2Σ_i Q_u(h_i), Σ||∇h_i||²=A. 
Definiraj q_*=(2K)^(-4)>0, sigurni bazen
Bν={u∈X: UZ<q_*ν⁴}.
Ako u∈Bν, Q_u(h)≥(ν/2)||∇h||², Z'≤−νA i U'=−2νZ≤0. Stoga UZ ne raste dok je putanja u bazenu. Kontinuitet na glatkim prefiksima isključuje prvi izlaz iz stroge zone. Z je uniformno omeđen na svakom konačnom prefiksu, pa standardni H¹ kriterij nastavka daje T_max=∞. Nije pretpostavljena buduća regularnost. Isto vrijedi za zatvoreni prag UZ≤q_*ν⁴, ali otvorenu zonu biramo radi stabilnosti i definicije dosežnosti.

Ako v bude bilo koja druga stvarna glatka putanja iste ν na zajedničkom intervalu i h=v−u, vrijedi H'=−Q_u(h)≤−(ν/2)||∇h||² kada je referenca u u sigurnom bazenu. To dokazuje kontrakciju prema referenci za sve moguće glatke promjene, ali ne samo po sebi globalnu egzistenciju proizvoljno velike L² perturbacije.

## 3. Konačna fizička granica za svaku početnu konfiguraciju

Neka t_B(u₀) bude infimum vremena ulaska stvarne putanje u Bν, ili +∞ ako ne postoji. Dok ne uđe, UZ≥q_*ν⁴. Na svim glatkim prefiksima bez ulaska, energetska jednakost daje
(U²)'=2U U'=−4νUZ≤−4q_*ν⁵.
Integracijom, U(t)²≤U₀²−4q_*ν⁵ t. Definiraj
T_B(u₀)=U₀²/(4q_*ν⁵)=4 K⁴ U₀²/ν⁵.

Za nenulto u₀: ako T_max(u₀)>T_B(u₀), mora ući u Bν prije ili najkasnije na T_B. Jer bez ulaska desna nužna ograda postiže nulu; u glatkom trenutku T_B to znači u=0 (što je u Bν). Ako u=0, jedinstvenost daje nultu budućnost. Ulazak tada iz §2 daje globalnu regularnost. Obrnuto, svaka globalna glatka putanja svakako opstaje iznad ovog konačnog horizonta, pa mora ući do T_B. 
Dakle za svaki nenulti dopušteni početni uvjet imamo egzaktno ekvivalentne tvrdnje:
T_max=∞ ⇔ t_B<∞ ⇔ T_max>T_B(u₀).
Nulto stanje već je u bazenu od t=0.

**Bitna posljedica:** za čitavu klasu s U₀≤M univerzalni konačni horizont T_B(M)=M²/(4q_*ν⁵) je dovoljan: dokaz da svi postojano glatko prežive taj horizont dokazuje globalnost svih tih početnih stanja. Ne smije se pretpostaviti glatkoća do T_B. Kandidat singularnosti mora prije ili na tom horizontu prestati biti gladak i izbjegavati Bν kroz cijeli glatki prefiks. Ovo je klasični tip energije + mali kritični podatak, korišten kao točna teorija dosegljivosti; nije dokazana nova opća ograda do horizonta.

## 4. Topološka klasifikacija i rigorozna verifikacija klasa

R={u₀∈X:T_max=∞}={u₀ koji dosegnu Bν u konačno vrijeme} je otvoren u H^s. Dokaz: za svako u₀∈R uzmi konačno vrijeme t sa strogim UZ<q_*ν⁴. Stvarna referenca je glatka do tog t i lokalna H^s stabilnost na cijelom kompaktnom prefiksu daje susjedstvo početnih podataka sa zajedničkim glatkim postojanjem do t i neprekinutom ogradom UZ<q_*ν⁴ na kraju. §2 potom dokazuje njihovu globalnost. Nije dovoljan samo L² radijus. 
Komplement singularnih početnih stanja S=X\R je zato relativno zatvoren u H^s (može biti prazan). Ovo ne dokazuje da je S bez unutrašnjosti, niti da su sve racionalne aproksimacije dovoljne za odlučivanje. 

Za kompaktnu klasu C⊂X s U₀≤M, ako je svaki član regularan, gornja otvorena susjedstva tvore pokrov; kompaktnošću postoji konačan podpokrov i svaki član istog konačnog podpokrova ima dokaziv ulazak u Bν do T_B(M). Certifikati trajektorija s rigoroznim rezidualima i H^s nastavkom mogu se koristiti za taj pristup. Suprotno, samo finitno ili prebrojivo mnogo nužno gusto odabranih numeričkih testova nije dokaz da je C, a kamoli cijeli X, pokriven. H^s kugle na R³ općenito nisu kompaktne (prostorni pomaci i visokofrekvencijski bijeg).

## 5. Radni pravac

Matematička definicija proizvoljnog početnog uvjeta sada ima i budući zakon u dokazanim klasama. Svaka dodatna klasa mora imati:
(1) opis dovoljnog početnog stanja,
(2) egzaktan potpisani zakon slijeda dopuštenih stanja,
(3) dokaz zajedničkog trajanja/konvergencije i očuvanja punog NS,
(4) ili strog certifikat dosezanja Bν, ili precizno otvorenu prepreku.
Tražimo novu univerzalnu ogradu koja sprječava singularnost prije T_B bez pretpostavke globalnosti. Fiksni profili, rigidna obnova i uvjetno ograničene klase iz prethodnih izvoda upotrijebiti samo u njihovim hipotezama. Nijedna cijena se ne knjiži dvaput. ¾D₃ netaknuto.
