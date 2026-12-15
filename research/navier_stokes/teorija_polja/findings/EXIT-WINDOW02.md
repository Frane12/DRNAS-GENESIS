# EXIT-WINDOW02 — kvadrat relativne energije i tenzorski rezidual

15.12.2026. · EGZAKTNO: uvjetna energijska nejednakost i optimizacija. UVJETNO: izlaz iz certificiranog glatkog prefiksa. R³ OPEN. Nastavlja EXIT-WINDOW01 i STRESS-ANGULAR03; nije tvrdnja bibliografske novosti.

## Izvod
Na fizičkom R³, uz unitarni Fourier i X=(2π)^(-3/2)∫|ξ|^(-1)|vhat|, zadržati oštru interpolaciju X(e)^4≤y g²/(4π²), y=||e||₂², g=||∇e||₂. u je glatko neforsirano solenoidalno NS rješenje na [a,b]; p glatka solenoidalna aproksimacija, dovoljan pad za integracije po dijelovima. Rezidual f=p_t−νΔp+Πdiv(p⊗p)=f0+Πdiv R, gdje F≥||f0||₂, H≥||R||₂ (Frobenius), α≥||S_p^-||∞,op≥0; sve rigorozno ograđeno cijelim prostorom i vremenom. U slabom smislu test s e daje y'/2+νg²≤αy+F√y+Hg. Cauchy i Young za 0<θ<1 daju

    y' ≤ 2αy+2F√y+H²/(2θν)−2(1−θ)νg².

Neka U≥0 bude verificirani omotač y, npr. rješenje U'=2αU+2F√U+H²/(2θν) s U(a)≥y(a) i pozitivnim početnim U(a) kad treba zbog usporedbe. Za H=0 može se uzeti θ=0 uz izostavljanje člana H²/θ. A(t)=∫_a^t α. P≥X(p) obuhvaća puni rep; β=ν je konzervativni Lei–Lin prag (doi:10.1002/cpa.20361), m=(β−P)_+. Ako X(u)≥β gotovo svugdje, na m>0 slijedi yg²≥4π²m⁴; na m=0 nejednakost trivijalno vrijedi. Množenje s 2y≥0 daje

    (y²)' ≤ 4αy²+4F y^(3/2)+H² y/(θν)−16π²(1−θ)ν m⁴.

Integriranjem uz e^(−4A) i usporedbu s U² dobivamo

    e^(−4A(b)) y(b)² +16π²(1−θ)ν∫_a^b e^(−4A)m⁴ ≤ e^(−4A(b))U(b)².

Ako je drugi član strogo veći od desne strane, pretpostavka neizlaza proturječna je nenegativnosti y(b)². Slijedi skup pozitivne mjere vremena X(u)<β, globalni nastavak glatke putanje iz takvog trenutka uz uvjete Lei–Lin (vidi EXIT-WINDOW01). Sâm rezultat ne certificira prethodni glatki prefiks ni puni rezidual. H=0, F=0 daje U(b)=e^(2A(b))U(a); nova granica 16π²ν∫e^(−4A)m⁴>U(a)² dvostruko snižava prag integrala u odnosu na raniji ponderirani EXIT-WINDOW01 kad F=H=0 (uz M²=U). Za F>0/H>0 ne tvrdi se univerzalna dominacija svih ranijih kriterija; koristiti najbolji dokazivo zadovoljen test. Jednakost nije dovoljna. Nema pretpostavke univerzalnog gašenja ni budućeg maksimuma.

## Čisti tenzorski rezidual i optimalan θ
Ako F=0, označi B=U(a), C=(2ν)^(-1)∫_a^b e^(−2A)H² i I=∫ e^(−4A)m⁴. Tada e^(−2A(b))U(b)=B+C/θ. Dovoljan uvjet jest

    16π²ν I > (B+C/θ)²/(1−θ).

Za C>0 jedinstveni unutarnji minimum ima Bθ²+3Cθ−2C=0, odnosno θ*=4C/(3C+√(9C²+8BC)). Derivacija logaritma funkcije ima predznak polinoma, koji strogo raste na (0,1); rubovi divergiraju. B=0 daje θ*=2/3. C=0, B>0 daje θ=0; oba nula uz pozitivan margin izlaz izravno slijedi iz y=0. Ovo je optimizacija konkretnog Youngova rastava, ne optimalnost svih PDE procjena. Dimenzije: y,U,B,C=L⁵/t²; g=L^(3/2)/t; H=L^(7/2)/t², F=L^(5/2)/t², α=1/t, m=L²/t. Obje strane uvjeta imaju L¹⁰/t⁴. R može biti stresna pogreška aproksimacije, nije nova fizička sila. Periodički identitet relativne energije vrijedi uz dosljedan prostorni prosjek; R³ interpolacijsku konstantu i prag ne primjenjivati na T³.

## Provjere i granice
Lokalno izvršen check.py: 12.000 Fraction regresija; 36 periodičkih punih 3D RHS dijagnostika (12 parova mreža/seed/viskoznost × tri θ; N16/24, ν=.003/.08), 16 provjera optimuma θ. Maksimalni defekt relativne energije 3.660266534311063e−16; minimalna pozitivna rezerva tenzorske ograde 2.2335263479472225; Young 2.33044876525168; max relativni defekt stacionarnosti 2.1984614349013e−16. Polja su trenutni solenoidalni početni parovi, nisu evoluirane putanje, ne testiraju R³ normu. Brojčane kontrole nisu dokaz univerzalne nejednakosti; analitički izvod je zaseban. Nema novih DNS evolucija, nema neovisne stručne recenzije. Izvor SHA256 66b56428c6b980dd85a3ea2376e91b2fa2dd870a5402b84836ce8b67a196a35d, lokalni JSON 9599fe32f09220836c26bbcbc9949776a9d162fcfeb21ff7a625295c0ed5911d.

## Globalna sinteza i provenance
EXIT-WINDOW01 CI 49452381439 / job 152228764641 SUCCESS: 9000 Fraction, 15 radijalnih kvadratura, 4.440892098500626e−16 maksimalni defekt ekstremizatora. Artefakt 16839205565, digest 2dc1150f82c2ba197df775abe80fb7c09f06537bee88de8d0795218060ddd4ab iz metapodataka; izlazni ZIP nije neovisno preuzet u ovom auditu. Na početku ciklusa HEAD 921a4cb309253c77be774314d5550db2cdc6a791, 20 zadnjih runova SUCCESS, aktivni/queued 0, pregledano 50 otvorenih PR-ova, issue416 i RAW08, EXIT63_PENDING, 178 čvorova sinteze; pristup zbirnom workflow endpointu odbijen. Pronađen tekstualni isječak iz izvornog 2.6, ne puna recenzija. Povijesni certifikati EXIT63–69 (trogaussovski A=.2 ν=.08) nisu pribavljeni; raniji prijavljeni prefiksi nisu prihvaćeni kao dokaz. Native SAT/MATH/NHC NOT_RUN. Odabrana grana dopušta direktno korištenje certificiranog L² tenzorskog reziduala umjesto derivacije, uz odvojenu kontrolu P, α, inicijalne pogreške i glatkog prefiksa. Sljedeća obveza: pribaviti puni kontinuumski rezidualni tenzor i verifikaciju omotača za trogaussovski ulaz; testirati konkretan prozor uz ν=.08 bez pretpostavljanja β=2ν. RAW08 S_K, H12, FT31-I, EXIT_R3, GLOBAL_R3 ostaju OPEN. Nema novih nezavisnih dokaznih grana; nova nejednakost je izvedena iz iste relativne energije i interpolacije. Povijesne izvorne PDF-ove ne mijenjati.


## Završni CI audit
[Run 49459591045](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49459591045), job 152253051716 SUCCESS. Artefakt [16842142340](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49459591045/artifacts/16842142340) neovisno preuzet: SHA-256 i CRC PASS, result.json byte-identičan lokalnom (SHA-256 9599fe32f09220836c26bbcbc9949776a9d162fcfeb21ff7a625295c0ed5911d). Prijavljeni udaljeni worker blob e452351b3193c66463ed7cebaab9245fe005fbb6 razlikuje se od lokalnog 9b63286123ff08a550f54deb9ccae8ba56970af6; algoritam u pročitanom tekstu odgovara lokalnom, ali byte-identitet izvora nije potvrđen. Ne prešutjeti tu provenance razliku. [Audit](../evidence/EXIT-WINDOW02/log_review02.json). Nema novog dokaza EXIT-a niti globalnog R³.
