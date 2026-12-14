# H12 · Usporedba izbora modova

[Zajednički nalaz i reprodukcija](../RAW-H12-DISSIPATION40/README.md) · [CORE WINDOW39](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49236592337) · [Odabrani modovi](supports.json)

Koristimo isti H12 iz HOLDOUT33 i istu osnovnu mrežu kao u ADAPT36. [Konstrukcija](panel.py) polazi od 320 modova. Na prvih 12 izvornih ćelija računamo gornje ograde $F_{k,i}$ koeficijenata punog reziduala. Dodajemo po 80 konjugiranih parova za usporedbu s jednakim brojem modova. Za $s_k=|k|^2$ rangiramo izostavljene modove na dva načina

$$
M_k=\max_{i\le12}s_kF_{k,i}^2,\qquad
W_k=\sum_{i=1}^{12}\frac{s_k F_{k,i}^2}{r_{1,i}}
\prod_{j=i+1}^{12}\exp(\gamma g_j h).
$$

Drugi izraz daje prednost doprinosima koji se mogu dulje pojačavati prije zadanog kraja. Težine se računaju s gornjim aproksimacijama eksponencijala i pozitivnih veličina iz koda. Služe izboru referentnih modova. Nakon odabira svaka se referenca računa od početka uz sve izlaze konvolucije. Dva izbora dijele 228 od 240 parova.

Na 12. koraku bez dodatne vremenske podjele dobivamo 0,01627740 prema 0,01587705 za ogradu norme gradijenta pogreške. Oba pristupa prolaze 16 punih koraka. Uz 16 podjela oba dosežu 17,8125 izvornih koraka. Za 960 modova koristi se isti ponderirani rang s 320 dodanih parova. Za 1 920 modova [sljedeći pokus](../RAW-H12-DISSIPATION40/dissipate.py) ponovno rangira s reference od 960 modova na 16 ćelija i dodaje 480 parova.

[Program](window.py) podržava obični Python i opciju --fast. [Ubrzanje](fast.py) koristi [cjelobrojnu konvoluciju](kernel.cpp) uz provjeru granica ulaza i prelijevanja zbrojeva. Za negativne valne vektore koristi se konjugiranost. Ograde reziduala koriste iste Bernsteinove težine i isto vanjsko zaokruživanje kao u HOLDOUT33. Odvojeni posao u Pythonu iznova je izgradio sve skupove iz ovog direktorija. Na 320 modova prvih 20 polinoma i svih ograda reziduala podudara se s prethodnim lokalnim računom.
