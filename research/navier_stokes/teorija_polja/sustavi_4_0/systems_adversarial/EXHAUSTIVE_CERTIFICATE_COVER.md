# DRNAS — neiscrpni pokrov svih regularnih početnih konfiguracija
30.12.2026. **Konačni certifikati, egzaktna obuhvatnost pozitivne klase, precizni komplement. Ne predstavlja rješenje globalne regularnosti.**

## 1. Cilj
Fiksiraj izvorni neforsirani 3D NS na R³, ν>0 i X=H^s_σ, s>5/2. U STATE_GRAPH_SAFE_BASIN.md definirali smo otvoreni sigurni bazen Bν={UZ<(ν/(2K))⁴}, K=C_S^(3/2), i dokazali T_max=∞ iff stvarna putanja doseže Bν. ROBUST_BASIN_REACHABILITY.md daje dvije stroge provjere za bilo koju dovoljno regularnu solenoidalnu referencu w s punim rezidualom
r=w_t+νLw−N(w).
Nije potrebno da w bude stvarna NS putanja niti da unaprijed znamo je li u₀ regularan.

Sada dokazujemo da sustav tih certifikata ne pokriva samo posebne sheare ili unaprijed odabrane konfiguracije: može pokriti **svaku stvarnu globalno regularnu početnu konfiguraciju**, konačnim opisom reference. Dovršeni globalni dokaz zahtijevao bi da taj pokrov pokrije cijeli X.

## 2. Konačan opis klase

Odaberi jednom prebrojiv gust skup glatkih solenoidalnih polja u H^s_σ i njegov racionalni linearni omotač V. Na primjer, može se uzeti prebrojiva familija Fourierovih funkcija kompaktnog frekvencijskog nosača; Lerayeva projekcija je omeđena u H^s pa je gusta solenoidalna podfamilija moguća. Nije potrebno da V sadrži svako u₀ egzaktno.

Konačni opis reference:
- racionalni T>0, konačna particija 0=t₀<…<t_m=T s racionalnim rubovima;
- w_i∈V, između rubova w(t) afino interpolira w_i i w_{i+1};
- racionalne pozitivne početne granice d,e za ||u₀−w(0)||₂, ||∇(u₀−w(0))||₂;
- rigorozne nenegativne gornje granice β≥∫₀ᵀ b, γ≥∫₀ᵀ B, R₁≥∫ρ, R₂≥∫ρ², W₀≥||w(T)||₂,W₁≥||∇w(T)||₂,
  b=||S(w)||∞, B=2||∇w||∞+C_S||∇²w||₃, ρ=||r||₂.
Sve granice se računaju na punoj referenci, ne na nepoznatoj stvarnoj putanji. Za certifikat ne dopuštamo izostavljanje izvanreznog nelinearnog reziduala. w je kontinuiran i po dijelovima C¹ u vremenu, pa sve potpisane bilance vrijede gotovo svuda, bez skokova stanja na rubovima.

Zbog β,γ,R pozitivnih, dovoljni su eksplicitni brojevi
D=e^β(d+R₁),
E=e^(2γ)(e²+2R₂/ν).
Ovdje E je ograda Z_h, ne kinetička energija. Koristimo dva zadana stroga testa:
(I) K(D² E)^(1/4)<ν/2,
(II) (W₀+D)(W₁+√E)<ν²/(4K²).

Svaka klasa C(w,d,e)={u₀∈X: ||u₀−w(0)||₂<d, ||∇(u₀−w(0))||₂<e} s validnim granicama i ta dva PASS testa ima dokazivu zajedničku budućnost: puna NS postoji do T, ulazi u Bν i postoji glatko zauvijek. Ako certifikat pada, ne daje tvrdnju o singularnosti. To su otvorene klase u H^1 topologiji relativno na X (ne samo H^s).

## 3. Teorem obuhvatnosti: svi regularni podaci imaju konačni certifikat

**Tvrdnja.** R={u₀∈X:T_max(u₀)=∞} je upravo unija svih gore opisanih validnih konačnih C(w,d,e).

Jedan smjer je dokaz certifikata (I)-(II). Za drugi smjer neka je u₀∈R, ali ne zahtijevamo da verifikator zna to unaprijed. Stvarna referenca u postoji i glatka je do svakog konačnog vremena; iz sigurnog bazena možemo odabrati racionalni T>0 pri kojemu
||u(T)||₂||∇u(T)||₂<ν²/(4K²) s pozitivnom marginom.
Na [0,T], u∈C(H^s), u_t∈C(H^{s−2}). Iz jednadžbe i s>5/2, L:H^s→H^{s−2}, N:H^s→H^{s−1} kontinuirani (na omeđenim skupovima lokalno Lipschitz).

Izaberi racionalne particije s h→0, interpoliraj u(t_i). Uniformna kontinuitetnost u vremenu daje konvergenciju interpolanta u C(H^s). Na otvorenom podintervalu derivacija interpolanta je srednja vrijednost u_t, pa se u H^{s−2} uniformno (osim konačnih rubova) približava stvarnom u_t. Zatim svaki čvor aproksimiraj racionalnim w_i∈V s H^s pogreškom o(h), za jednoliku mrežu (ili o(min duljina susjednih intervala) za nejednoliku). Dodatna derivacijska pogreška je tada o(1). Dobivamo w^{(n)} s
sup_t ||w^{(n)}−u||_{H^s}→0,
ess sup_t ||w^{(n)}_t−u_t||_{H^{s−2}}→0.

Zato puni rezidual r_n=w_t+νLw−N(w) →0 uniformno gotovo svuda u H^{s−2}, pa i u L²_x. Slijedi ∫ρ_n→0, ∫ρ_n²→0. Sobolevljeva ugradnja H^s→W^{1,∞}∩W^{2,3} za s>5/2 daje uniformno omeđene β,γ. U početnom trenutku ||u₀−w_n(0)||₂ i ||∇(u₀−w_n(0))||₂→0. Izaberi racionalne pozitivne d_n,e_n iznad tih pogrešaka koji također teže nuli.

Stoga D_n,E_n→0, dok terminalni W_0,W_1 mogu biti proizvoljno blizu stvarnim normama u(T). Od dovoljno velikog konačnog n oba stroga testa vrijede. Racionalne gornje granice biraju se s dovoljno malom nadogradnjom (za β,γ dovoljna je bilo koja fiksna zajednička veća granica). u₀ pripada C(w_n,d_n,e_n). Time je dokazano R⊂unija, bez pretpostavljanja bilo kakve zajedničke ili jedinstvene buduće referentne putanje za različite konfiguracije.

**Važno:** dokaz je teorem postojanja konačnog certifikata za svaku regularnu konfiguraciju. Ne dokazuje da će proizvoljan pokušaj izračuna takvog certifikata uspjeti, niti da ga ima singularni kandidat. Singularity set je egzaktno komplement pokrova. Ne mijenjamo otvoreni problem u tvrdnju da pokrov već obuhvaća X.

## 4. Konkretna arhitektura konačnih matematičkih referenci (s≥4)

Za glatka početna polja može se koristiti još konkretnija prebrojiva familija: Fourierovi polinomski ili komadno polinomski koeficijenti na konačnom broju racionalnih kutija u kompaktnim annulusima, s rationalnim kompleksnim koeficijentima i uparenim `k,-k` radi realnosti, i oblikom v̂(k)=k×b(k) gdje je b komadno polinom i b(−k)=−conj b(k). Time je divergencija egzaktno nula, bez potrebe za racionalnim približavanjem nule u solenoidalnoj projekciji. Na annulusima |k|≥ε svaki solenoidalni v̂ ima takvu potencijalnu reprezentaciju s L² koeficijentima b; gustoća rationalnih step/polinomskih funkcija, zatim ε↓0 i gornji rez→∞ daju gustoću u H^s. Prostorna polja imaju sve H^m norme za svaki konačan m, ne nužno Schwartzove prostorne težine.

Za takve reference:
- linearne Fourierove norme računaju se integriranjem polinoma na konačnim kutijama;
- puni B(w,w) u Fourieru je konvolucija; prije Lerayove projekcije zbrojevi konvolucija komadnih polinoma na kompaktnim kutijama mogu se podijeliti na konačno mnogo polinomskih područja; nakon projekcije je rationalni izraz u k s mogućom izoliranom singularnošću nazivnika |k|² u nuli, ali sama projekcija ima operator-normu ≤1;
- punu L² normu r može se omeđiti proizvoljno precizno ako se izostavljeno malo područje oko k=0 zasebno omeđi analitički, a ostatak intervalskom integracijom zadrži svaku potpisanu kombinaciju prije kvadriranja. Referentni w je afino polinomski u t pa r izvan rubova stupnja ≤2 u vremenu. ∫ρ² može se prvo integrirati u vremenu, a ∫ρ≤sqrt(T∫ρ²); nema prebrojavanja istog reziduala kao novih fizičkih donora.
- β,γ se mogu gornje omeđiti Fourierovom L¹ normom gradijenta i interpolacijom L²/L∞ za Hessian; za s≥4 te ograde ostaju uniformne pri H^s aproksimaciji (Cauchy s integrabilnim Fourierovim težinama). Za niži s>5/2 koristi se ugradnja iz §3.

Ovo je matematički plan konačno provjerljivih racionalnih enclosures, ne izvještaj o dovršenoj softverskoj implementaciji intervalskog verifikatora. Kontinuumske integracije i koeficijenti (uključujući Fourierovu normalizaciju, ν ako nije racionalan, eksponencijal) moraju imati provjerljive vanjske granice. Bez efektnog prikaza ulaznog u₀/ν ne tvrdi se univerzalna algoritamska odlučivost.

## 5. Beskonačno stablo kao precizna opća klasifikacija

Svi konačni opisi iz §2 su prebrojivi; validne opisane klase možemo označiti C₁,C₂,…. S=X\∪_j C_j je egzaktni skup singularnih početnih stanja (moguće prazan) u zadanoj klasi X. Za kompaktnu početnu familiju K⊂X postavi
K_n=K\∪_{j≤n} C_j.
To je opadajući niz relativno zatvorenih kompaktnih skupova. Ako za neko n K_n=∅, imamo konačni pokrov i dokaz globalne regularnosti cijelog K. Ako je svaki K_n neprazan, kompaktnošću i svojstvom konačnih presjeka postoji u₀∈∩_n K_n; po teoremu obuhvatnosti taj isti u₀ pripada S. Ovo je egzaktna kontrastna logika, ali ne proizlazi iz provjera finitno mnogo nepraznih K_n. Traži se dokaz svih n ili stvarni pokrov, ne promjena u₀ iz etape u etapu.

**Zašto nije dovoljno samo proširivati numeričku bazu konfiguracija:** X je beskonačnodimenzionalan Hilbertov prostor; svaki kompaktni skup ima praznu unutrašnjost (zatvorena kugla sadrži ortonormirani bijeg), pa iz Baireova teorema ne postoji prebrojivi kompaktni pokrov cijelog X. Čak i fiksne energetske i gradijentne norme ne kontroliraju automatski prostorne/frekvencijske repove. Zbog toga opći dokaz treba novu uniformnu fizičku ogradu relativno zatvorenog komplementa ili njegovu preciznu kontrolu kroz stvarni operator. 

Sigurni bazen, puni rezidual, signed response i svi prethodni fizički filtri sad pripadaju istom sustavu. Nijedna cijena nije dodatno knjižena. ¾D₃ netaknuto. Globalna regularnost OTVORENA.
