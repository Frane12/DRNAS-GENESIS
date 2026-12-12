# FIELD-3-0 · Kada se energija pojasa ponovno povećava?

**12.12.2026.** · [Glavni dokument, str. 1–18](../DRNAS_Teorija_polja_fluida_3_0.pdf) · [Manifest i rezultati](../evidence/FIELD-3-0/manifest.json) · [Polazno stanje repozitorija](https://github.com/Frane12/DRNAS-GENESIS/tree/03976541274dd69727ca2100d040a80fec3fe0c1/research/navier_stokes/teorija_polja/)

Za jedan glatki periodički početni uvjet rast energije u izdvojenom pojasu vraća se dok ukupna energija opada. Vraća se pozitivan predznak derivacije. Za oporavak prethodne razine energije treba dodatno nadoknaditi gubitak.

## Analitički primjer i negativna kontrola

Koristimo bezdimenzijski torus $[0,2\pi]^3$, volumni prosjek, nultu srednju brzinu i puni nestlačivi sustav bez vanjske sile. Neka $Q_K$ izdvaja $K\le |k|<2K$, $u_K=Q_K u$ i $N(u)=-\mathbb P[(u\cdot\nabla)u]$. Neto snaga pojasa zadovoljava

$$
H_K=\frac{d}{dt}\frac{\|u_K\|_2^2}{2}=J_K-\nu\|\nabla u_K\|_2^2,\qquad J_K=\langle u_K,Q_KN(u)\rangle .
$$

Za $K=2$, $\nu=1/50$, $\varepsilon=1/1000$ uzmimo

$$
b=(\tfrac12\cos z,\cos x,\cos(x+y)),\quad w=(0,0,\tfrac12\sin(2x+y)),\quad u_0=b-\varepsilon w.
$$

Budući da je $Q_2 b=0$ i $Q_2 N(b)=w$, dobivamo $H_2(0)=-\varepsilon/8-\varepsilon^2/80$. Promjena samo faze iz minusa u plus u izrazu za $u_0$ čuva sve početne modalne energije i daje $H_2(0)=+\varepsilon/8-\varepsilon^2/80>0$. To isključuje određivanje predznaka iz samih modalnih energija.

Na $[0,1/500]$ izvod sa str. 4 daje $H'_2>0{,}09$. Gornja ograda za $H_2(0{,}00085)$ je negativna, a donja za $H_2(0{,}00120)$ pozitivna. Slijedi točno jedna nultočka na tom intervalu. Interpolacija na mreži 32³ s korakom 0,00005 daje približno 0,00099998. Zaključak o jedinstvenosti vrijedi samo za zadani ulaz i vremenski raspon.

### Provjera brojeva sa stranice 4

Sljedeći Python 3 izračun koristi racionalne brojeve i ogradu $e^x\le 1/(1-x)$ za $0\le x<1$. Izvršen je uz uključene provjere. Pretpostavlja analitičke procjene iz PDF-a.

```python
from fractions import Fraction as R
e, T, nu = R(1,1000), R(1,500), R(1,50)
a, D = R(354,1000), R(35,1000)
assert R(353,1000)**2 < R(1,8) < a*a
r = (e*a + R(3,4)*T) / (1-3*T)
assert r < R(19,10000) and (18+16*nu)*r < D
assert (R(3,4) + e*a*(3+R(15,4)+5*nu))/(1-13*T) < R(4,5)
def error(t):
    return D*(a*t+a*abs(t-e)+D*t)
left, right = R(17,20000), R(3,2500)
assert (left-e)/8 + error(left) == -R(851,160000000)
assert (right-e)/8 - error(right) == R(773,125000000)
lower = (R(353,1000)-D)**2 - (e*a+T*D)*(24+16*nu)*R(4,5)
assert lower == R(2902333,31250000) > R(9,100)
print("OK")
```

## Rad na finim skalama

Neka je $W_K$ supremum integrala $J_K$ preko svih podintervala od $[0,T)$ trajanja do $1/(\nu K^2)$, uključujući nultu duljinu. Ako je $M_K=\sup_{t<T} E_K(t)$, onda je $W_K\le 9 M_K$ i $M_K\le E_K(0)+W_K/(1-e^{-2})$. Prva ograda slijedi iz bilance energije pojasa, a druga iz prigušenja na uzastopnim viskoznim intervalima. Na str. 7–8 izveden je dovoljan uvjet za nastavak glatkog rješenja. Potrebna kontrola $K W_K/\nu^2$ na svim dovoljno finim skalama ostaje otvorena.

## Što je provjereno na poljima

- **43 konfiguracije** obuhvaćaju 31 početni račun i 12 provjera prognoze na četiri ulaza i tri mreže. Lokalni periodički Fourier–Galerkinov račun koristi RK4, dvostruku preciznost i rez $\max_i |k_i|<N/3$. Najfinija lokalna mreža je 96³. Ponovljene mreže i preklapajući intervali međusobno su povezani.
- **Pet arhivskih polja** uspoređeno je bez pomaka faze. Umjesto rotacijskog oblika u izvornom računu ovdje se koristi divergencija tenzora brzine. Najveća relativna razlika u normi $L^2$ iznosi $1{,}634\cdot 10^{-15}$. Manifest navodi SHA-256 bajtova početnog niza koeficijenata.
- **Lokalna bilanca** za aproksimaciju $v$ i fiksnu težinu $w$ uključuje $\int w v\cdot r_G$, gdje je $r_G=v_t-N(v)-\nu\Delta v$. Na 12 snimki i šest težina najveći apsolutni ostatak poslije korekcije iznosi $1{,}50\cdot10^{-12}$. Sama korekcija mijenja predznak s mrežom.
- **Razlučivost** je zasebna provjera. Prema [dnevnicima uz PR 379](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/48947488805), pri $t=0{,}12$ razlika energije između 256³ i 384³ iznosi oko 0,0015 %, a $Q=\|\Delta u\|_2^2$ raste za 64,62 %. Visoke derivacije ostaju osjetljive na mrežu.

### Prognoza s mreže 48³ uspoređena s ishodom na 80³

Uz $\nu=0{,}001$ do $T=0{,}15$ računamo $P_1=H+hH'$ i $P_2=P_1+h^2 H''/2$. Odgovor dajemo samo kad je $|P_2-P_1|\le |P_2|/2$ i $|P_2|>10^{-10}$. Na str. 13 glavna tablica uspoređuje predznake unutar mreže 48³. Ovdje koristimo usporedbu s finijom mrežom iz odlomka ispod te tablice.

| Horizont | Svi parovi | Dani odgovori | Bez odgovora | Krivi predznaci među odgovorima |
|---:|---:|---:|---:|---:|
| 0,005 | 476 | 475 | 1 | 1 |
| 0,020 | 428 | 363 | 65 | 0 |
| 0,050 | 332 | 126 | 206 | 6 |

Na završetku je udio izostavljene nelinearnosti na 80³ i dalje 21–30 %. Usporedba daje mjeru osjetljivosti na mrežu. Kontinuirana pogreška ostaje nepoznata.

## Veze sa zasebnim kampanjama

[MIN11–13](PACKET-MIN11-13-INTEGRATED-AUDIT.md), [MIN14](https://github.com/Frane12/DRNAS-GENESIS/pull/400), [MIN15](https://github.com/Frane12/DRNAS-GENESIS/pull/401), [MIN16](https://github.com/Frane12/DRNAS-GENESIS/pull/402), [MIN17](https://github.com/Frane12/DRNAS-GENESIS/pull/403) i [MIN18](https://github.com/Frane12/DRNAS-GENESIS/pull/404) razmatraju kapacitet, fazu, poništavanje i trajanje pada. U MIN16 od 104 prijavljena intervala ostaje 89 nakon izdvajanja 15 brojčano praznih. Provjera vrijedi na uzorcima. Usporedba istraživačkih zapisa ne mijenja status tih grana.

[CLOSURE21](https://github.com/Frane12/DRNAS-GENESIS/issues/291#issuecomment-7651273246) prati poravnanje, a [CLOSURE22](https://github.com/Frane12/DRNAS-GENESIS/issues/291#issuecomment-7651611182) razlikuje pozitivno istezanje od rasta iznosa vrtložnosti. Za iste 64 čestice na mrežama 32³, 40³ i 48³ istezanje se obnovilo za 3, 4 i 2 čestice. Iznos vrtložnosti u tom je koraku porastao za 1, 2 i 1 od njih. Ti su pokusi zasebna skupina izvan 43 konfiguracije ove dopune.

## Granice provjere i nastavak

Ponovljene su simboličke i racionalne provjere. Stručna provjera cijelog izvoda i formalna verifikacija ostaju otvorene. Sirova polja nisu priložena ovom javnom izdanju. Izvorni Core u ovoj dopuni ima status **NOT_RUN**. Opća regularnost ostaje **OPEN**, a rezultat za opće podatke na ℝ³ **UNKNOWN**.

Prvi sljedeći pokus treba usporediti iste čestice spektralnim vrednovanjem i interpolacijom te izdvojiti doprinos odrezanih modova. Za opći nastavak potrebna je apriorna procjena rada na svim dovoljno finim skalama. Za zaseban trogaussovski ulaz još treba intervalno provjeriti sve tri premise sa str. 15.
