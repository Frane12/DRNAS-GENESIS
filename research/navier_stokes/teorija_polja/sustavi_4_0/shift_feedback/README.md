# DRNAS – stvarna prostorna povratna veza na dvije 3DNS konfiguracije

29.12.2026. **Egzaktna bilanca na glatkom NS rješenju; konačni periodički Galerkin testovi. Globalna regularnost otvorena.** Bez nove sile, rezerve ili potrošnje ¾D₃.

Za dva glatka solenoidalna rješenja istog neforsiranog NS, e=u−w, m=(u+w)/2, L=−Δ i N(u)=−Π((u·∇)u). Kvadratnost daje N(u)−N(w)=DN(m)e; u srednjem polju ostaje N(e)/4. Zato e_t=DN(m)e−νLe, m_t=N(m)+N(e)/4−νLm. Za W=∫eᵀS(m)e vrijedi:
    
    (||e||²/2)' + ν||∇e||² = −W,
    (||m||²/2)' + ν||∇m||² = W/4.

Integracijom advekcije po dijelovima tlak/projekcija nestaje samo u energetskom sparivanju. Sumiranje druge jednadžbe s četvrtinom prve vraća postojeći energetski račun, ne dodaje disipaciju. Za w(x)=u(x+h) translacija je isto nativno NS rješenje, ne modificirani fluid; Parseval daje E_m+E_e/4=U/2, gdje su svi integrali u numerici prostorne sredine. Za svaki fiksni h, W=−Σ|exp(i k·h)−1|² Re(û*·N̂). Izravna prostorna kontrakcija koristi isti stvarni gradijent srednjeg polja. Na Galerkin mreži 3K<N osigurava egzaktan nulti mod kubičnog produkta bez aliasa. Nije dopušteno zbrajati ove bilance po različitim pomacima kao neovisne rezerve.

## Test

Izvorni FP64 periodički solver 45e779e7, scene 0 i 4. Fiksni pomaci h=2π d/den za den=32,16,8,4, d=e_x,e_y,e_z,(1,1,1). Svi iz t=0, bez resetiranja ili intervencije u solver. Probe mjeri 16 pomaka na svakoj prihvaćenoj točki; na određenim točkama i izravnu prostornu kontrakciju za pomake koji su cijeli broj ćelija. Nema interpoliranja polja. K=(N−1)/3 cjelobrojno. U, Z puna prostorna sredina, E_e=||e||²/2. Na četiri pojedinačna pomaka ne zahtijevamo isti predznak.

| Run | N | CFL djelitelj | ν | T | koraka | Z(T)/Z0 |
|---|---:|---:|---:|---:|---:|---:|
| shear32 | 32 | 2 | .004 | 4 | 225 | 4.34531 |
| shear32half | 32 | 4 | .004 | 4 | 448 | 4.34531 |
| shear64 | 64 | 2 | .004 | 4 | 469 | 4.34886 |
| tg32 | 32 | 2 | .02 | 12 | 534 | .135947 |
| tg48 | 48 | 2 | .02 | 12 | 534 | .135877 |

Shear64, r=2π/32: E_e(T)/E_e(0) = .962925 (x), 7.131265 (y), 13.907493 (z). Nelinearni rad −∫W je pozitivan u sva tri smjera, ali u x ga nadjačava ν∫||∇e||². U tg48 isti omjeri .112952, .112952, .176269: ukupna enstrofija ima maksimum kod t=2.7225, poslije se smiruje. Unatoč pozitivnom ukupnom nelinearnom unosu, viskoznost ga nadmašuje na svaka tri smjera od 0 do 12. To je stvarna potpisana razmjena, ne točkast zahtjev kočenja. 

2215 vremena, 35440 pomak-presjeka, 2292 izravne fizičke kontrakcije. Maksimalna apsolutna W razlika 2.30e−14, maksimalni trenutni defekt E_e bilance 7.33e−15, Simpsonov apsolutni defekt kroz cijelo vrijeme do 3.97e−7. Sve su to FP64 provjere, ne intervalske ograde. `results.json` daje odvojene cijene, povrate, vremenske i fizičke defekte; izvorni potpuni pasivni zapisi generiraju se reprodukcijom. Kontrolne sume CSV-a i gzip arhiva u manifestu.

**Strogi H² FAIL:** na T=4, shear32 i njegova vremenska polovica imaju zajednički relativni H² 1.88428e−5; shear32half vs shear64 0.125787 na zajedničkom kubičnom rezu (različita mreža i adaptivni korak, nije čista prostorna kontrola). TG32/TG48 na T=12, isti korak, daje 0.00589834. Nije potvrđen kontinuumski limes. Za male skale, u glatkom limesu zbroj ||δ_{r e_i}u||²/r²→Z; konačni r daje zbroj koji je uvijek odozgo ograničen sa Z zbog |e^{ik_i r}−1|≤r|k_i|. Ovdje sumarni omjer za r=2π/32 na shear64 pada s .996791 na .964463; na tg48 završava .983445. Ne dobivamo novu uniformnu ogradu prema r=0.

## Reprodukcija

Koristiti originalni `jni/records.hpp`, `jni/flow.hpp` iz izvornog commita 45e779e7 i isti pinned pocketfft header iz njegovog reproduce.sh. Kompajlirati probe.cpp kao originalni tests/run.cpp (g++ -O3 -std=c++17 -pthread; include oba direktorija). Napraviti direktorij za svaki run i pozvati:

    ./probe shear32 32 2 0 .004 4
    ./probe shear32half 32 4 0 .004 4
    ./probe shear64 64 2 0 .004 4
    ./probe tg32 32 2 4 .02 12
    ./probe tg48 48 2 4 .02 12
    python3 analyze.py

Analitički cilj ostaje uniformna kumulativna ograda potpisanog rada umanjenog za stvarnu viskoznu cijenu na r→0. Nema proglašenja globalne regularnosti.
