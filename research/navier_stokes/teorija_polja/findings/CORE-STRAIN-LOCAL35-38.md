# CORE 35–38 · Od deformacije do lokalne bilance enstrofije

14. prosinca 2026. · Nestlačiva 3D Navier–Stokesova jednadžba bez vanjske sile na normiranom periodičnom torusu.

**H05 na 192 moda zadovoljava ogradu za strogi pad enstrofije do vremena 6,25. H12 na 320 modova zadovoljava je do 175/288.** Zasebni primjer Turn pokazuje da ista provjera može prepoznati i početni rast i prijelaz u pad. Rezultati ovise o pretpostavkama kontinuirane usporedbe i traže neovisnu stručnu reviziju.

## Što povezuje četiri koraka

Za energiju $E=\|u\|_2^2/2$, enstrofiju $Z=\|\omega\|_2^2/2$, $J=\|\Delta u\|_2^2$ i proizvodnju $P=\int\omega^\top S\omega$ uz $S=(\nabla u+\nabla u^\top)/2$ vrijedi

$$
E'=-2\nu Z,\qquad Z'=P-\nu J,\qquad (Z-\lambda E)'=P-\nu(J-2\lambda Z)
$$

za stalni $\lambda$. Pomak u trećoj relaciji omogućuje užu donju ogradu za integral proizvodnje. Druga relacija određuje lokalni predznak promjene enstrofije.

| Korak | Što se provjerava | Izvod i podaci |
|---|---|---|
| [STRAIN-POWER35](../evidence/RAW-STRAIN-POWER35/README.md) | Kubična procjena deformacije uz puni rezidual pokriva 4/12 na istoj referenci. Profinjenje H07 dodaje peti slučaj. | [Izvod](../evidence/RAW-STRAIN-POWER35/DERIVATION.md) · [Rezultati](../evidence/RAW-STRAIN-POWER35/results.json) |
| [STRAIN-ADAPT36](../evidence/RAW-STRAIN-ADAPT36/README.md) | H05 prolazi na 128 i 192 moda. Na H12 osnovna usporedba staje u 15. podintervalu. | [Izvod](../evidence/RAW-STRAIN-ADAPT36/DERIVATION.md) · [Provjere](../evidence/RAW-STRAIN-ADAPT36/ci.json) |
| [RELATIONS37](../evidence/RAW-RELATIONS37/README.md) | Na svih 128 krajeva za H05 i prvih 14 za H12 integral proizvodnje od početka je pozitivan, a $Z$ i $Z/E$ manji su od početnih vrijednosti na bogatijim referencama. | [Jednadžbe](../evidence/RAW-RELATIONS37/EQUATIONS.md) · [Ograde](../evidence/RAW-RELATIONS37/BOUNDS.md) · [Rezultati](../evidence/RAW-RELATIONS37/results.json) |
| [LOCAL38](../evidence/RAW-LOCAL38/README.md) | Izravna ograda za $P-\nu J$ potvrđuje pad u svakom trenutku navedenih intervala H05 i H12. | [Izvod](../evidence/RAW-LOCAL38/DERIVATION.md) · [Rezultati](../evidence/RAW-LOCAL38/results.json) · [Dijagnostika](../evidence/RAW-LOCAL38/diagnostics.json) |

## Granice zaključka

- Izvorni HOLDOUT33 ostaje **2/12**. Ciljana pokrivenost poznatih podataka je **6/12** za H01–H05 i H07. Ponovljene slučajeve iz [paralelne provjere](RAW-HOLDOUT35-AUDIT36.md) brojimo jednom.
- Na H12 dodatna podjela samo skalarne usporedbe u ADAPT36 doseže $175/256$. Za lokalnu bilancu u LOCAL38 ostaje $175/288$. Ostatak prozora do $50/9$ je otvoren.
- Na zasebnom primjeru Turn s $\nu=0{,}001$ jedini maksimum enstrofije u prozoru $[0,0{,}03]$ leži u $0{,}0167039<t_*<0{,}0167289$. Pad proizvodnje objašnjava više od 99,94 % smanjenja stope $Z'$ do nule u tom primjeru. Četiri numerička proračuna na mrežama od 24³ do 48³ daju $t_*\approx0{,}01671637718$.
- [Objedinjene relacije i potpisani toplinski sat](RAW-UNIFIED-RELATIONS38.md) obrađuju zaseban skup izračuna. Pad $Z$ općenito ne određuje predznak promjene $Z/E$. Globalna regularnost na $\mathbb R^3$ ostaje otvorena.

## Trag provjere

[POWER35](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49227734941) · [ADAPT36](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49230274568) · [RELATIONS37](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49232067928) · [Identiteti](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49232318719) · [LOCAL38](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49233854612) · [Zakrivljenost](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49234092204)

Pri integraciji ponovno su provjereni identiteti, 1 857 prihvaćenih koraka iz sedam arhiva ADAPT36, 31 stanje iz RELATIONS37 i deset arhiva LOCAL38. Svih 631 usporedivih odsječaka ima neprazan zajednički presjek ograda. Postupci za ponavljanje nalaze se u pripadnim direktorijima.
