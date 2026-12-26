# Rezultati i provjere · 26. prosinca 2026.

[Početna stranica](../../README.md) · [Registar](INDEX.md) · [Podaci za grafove](evidence.json) · [Provjera brojki](verify.py)

## P4 na periodičkoj domeni

Kontinuumski nastavak prati jedan početni uvjet od t = 0. Svaki novi segment preuzima prethodno potvrđene ograde pogreške. Zadnja dva segmenta vode od 0,1947 preko 0,1961 do **79/400 = 0,1975**. Provjera je obuhvatila 38 segmenata, 1.975 mikrointervala i 9.480 modova u završnom centru. Račun je stao zbog vremenskog ograničenja. Granica izračuna nema značenje fizičkog preokreta.

![Vrijeme na kraju svih 38 prihvaćenih segmenata](p4.svg)

| Doseg | Što se može provjeriti | Izvori |
|---|---|---|
| Početni interval | Polinom stupnja 8 daje zasebne ograde za H > 0 do 0,032, H′ > 0 do 0,0275 i H″ < 0 do 0,012 | [Izvod](../../research/navier_stokes/ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment7/COMPLETE-DEGREE8-ADAPTIVE-CERTIFICATE.md) · [Provjera](../../research/navier_stokes/ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment7/verify_complete_degree8_adaptive.js) |
| 0,1884 | 32 segmenta, pokrivenost i prijenos pogreške | [Zapis](../../research/navier_stokes/ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment7/P4_STREAMED_01884_AUDIT.md) · [Rekonstrukcija](../../research/navier_stokes/ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment7/P4_FULL1884_RECONSTRUCTION_AUDIT.md) |
| 0,1917 → 0,1947 | Nastavak iste putanje | [0,1917](../../research/navier_stokes/ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment7/P4_STREAMED_01917_AUDIT.md) · [0,1947](../../research/navier_stokes/ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment7/P4_STREAMED_01947_AUDIT.md) |
| 0,1975 | Dva dodatna centra i provjera momenata | [Izvještaj](../../research/navier_stokes/ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment7/P4_STREAMED_01975_AUDIT.md) · [Pokretanje 51961746119](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51961746119) |
| 1.975 mikrointervala | Provjera lanca i afinih ograda H²/H³ | [Pokretanje 51966957270](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51966957270) · [Lanac](../../research/navier_stokes/ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment7/p4_interval_dependency_chain_1975.py) · [Afine ograde](../../research/navier_stokes/ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment7/p4_dynamic_h23_affine_barriers_1975.py) |

Završni radijusi pogreške u oznakama izračuna iznose E = 1890869/1562500000000 i X = 14964617213/500000000000000. Afina provjera H²/H³ vraća 0,00370619316498 i 0,7673335597608. Radijusi pogreške razlikuju se od samih fizikalnih veličina.

| Arhiva | ID | SHA-256 ZIP datoteke |
|---|---:|---|
| [P4 nastavak](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51961746119) | 17917998209 | `b9955e47f39fca22dc31b328a23b4fa6083128ff03abeeb22e2bd5a964a29399` |
| [Lanac 38/1975](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51966957270) | 17918982269 | `5588fa11d6de6b74c9fa255d14051678cc1c4df05510c577ba6c785ce51dacd7` |

## Predznak i integral do 0,1884

[Prva provjera](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51963391715) obuhvatila je sve intervale. [Neovisna provjera redoslijeda i prijenosa](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51963634702) i [profinjenje bez sirove ograde C₄](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51963971461) razriješili su predznak na preostalih 1.327 intervala.

![Usporedba prije i poslije profinjenja](gamma.svg)

Racionalne ograde integrala na istom intervalu vrijede za oba zasebna praga K > ½ i K > 1. Obje su maske aktivne na cijelom promatranom dijelu pa se njihovi doprinosi ne zbrajaju.

| Integrand | Donja ograda | Gornja ograda | Iznos negativnog dijela |
|---|---:|---:|---:|
| Γ | 23,34604350298471 | 24,25199289654549 | 0 |
| J/A | 0,04511399822498 | 0,04653025964786 | 0 |
| J/(AX) | 0,04406566592692 | 0,04543071723418 | 0 |

[Izvorni predznaci](../../research/navier_stokes/ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment7/P4-FULL1884-SIGNED-FINAL-OUTCOME.json) · [Profinjene ograde](../../research/navier_stokes/ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment7/P4-FULL1884-NOC4-POSITIVE-OUTCOME.json) · [Program za spajanje blokova](../../research/navier_stokes/ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment7/p4_signed_chunk_reducer.py)

**Provjera dviju gornjih ograda.** U [četiri disjunktna bloka po 471 interval](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51967015163) mješovita ograda pobijedila je gradijentnu 1.884 puta. Raniju ogradu poboljšala je 0 puta. Stvarna dominacija fizičkih članova ostala je neodlučena na 1.884 intervala. Referentni test izvora prolazi na svim intervalima, dok kriterij troška bilježi `fail_both` na svima. [Postupak](../../research/navier_stokes/ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment7/p4_mixed_gradient_envelope_bounded.py)

## Ekstremna numerička putanja

Tri izračuna pokrivaju t = 0,08595 do 0,08635. Svaki koristi vlastito polje. U svim uzorcima J i Γ su negativni, obje promatrane gradijentne komponente rastu i neto stopa D ostaje pozitivna.

| Kontrola | Δt | Uzorci | Završni r | Završna sekanta za r′ |
|---|---:|---:|---:|---:|
| N384 | 0,00002 | 21 | 0,1505667249534482 | 1,216122 |
| N384 s pola koraka | 0,00001 | 41 | 0,1505667249534485 | 1,216334 |
| N448 | 0,00002 | 21 | 0,1505667249534351 | 1,216122 |

[Povijest uzoraka](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51964605703) · [Sažeci putanja](../../research/DRNAS_EXTREME_RELATIVE_HISTORY_2026-12-26.json) · [Vremenska kontrola](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51963206438) · [Prostorna kontrola](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51955053373)

Razlika ponderiranog ortogonalnog integrala pri prepolovljenom koraku iznosi približno 2,93 × 10⁻¹². U [ranijem izvještaju](../../research/DRNAS_EXTREME_RELATIVE_HISTORY_2026-12-26.md) tangent je još bio u pripremi. [Dovršeni izračun](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51964777703) daje izravnu derivaciju na završnom polju N384.

![Doprinosi derivaciji omjera r](tangent.svg)

Za ℓP > 0 vrijedi r = 1 − G_A/(ℓP). Deriviranjem dobivamo

$$r'=-\frac{G_A'}{\ell P}+(1-r)\frac{\ell'}{\ell}+(1-r)\frac{P'}{P}.$$

Tri člana iznose −59,0269435262, +36,5117494557 i +23,7317395039. Zbroj iz punih vrijednosti daje **+1,21654543337**, dok D iznosi +22,3798896514. Dvije skale, 1/128 i 1/256, daju relativnu razliku 5,84 × 10⁻¹⁵. Izračun koristi aritmetiku pomičnog zareza u Galerkinovu modelu. Brojka opisuje slaganje dviju evaluacija. Pogreška prema kontinuumu ostaje zasebno pitanje.

[Izvorni kod tangenta](../../research/navier_stokes/ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment9/extreme_relative_second_tangent.py) · [Aksijalni tlačni događaj i granice certifikacije](../../research/navier_stokes/ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment7/FULL-NS-EVENT-CERTIFICATE-AUDIT.md)

## Ponovljiva provjera

Iz korijena repozitorija pokrenite

```sh
python3 docs/2026-12-26/verify.py
python3 docs/2026-12-26/verify.py --plots
```

Prva naredba koristi standardnu biblioteku i provjerava susjednost segmenata, broj intervala, odabrane racionalne ograde, četiri bloka i zbroj tangenta. Druga uz Matplotlib obnavlja grafove. Obje rade na [spremljenim sažecima](evidence.json). Za neovisnu rekonstrukciju iz polja trebaju izvorni programi i ulazne arhive.

Ključevi od 11 znamenki označavaju pokretanja, a oni od 12 znamenki pojedinačne poslove. Posao 160672829238 pripada lancu 51966957270, 160663373857 profinjenju 51963971461, a četiri posla 1606730… usporedbi 51967015163. Dnevnici i arhive na GitHub Actions mogu isteći. Sažeci čuvaju odabrane rezultate bez cijelih polja.

## Sljedeća pokretanja

[Nastavak P4 od 0,1975](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51966889375) i [tri staze prema 0,08665](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51964428161) izvan su ovog presjeka. Njihovi ciljevi nisu uključeni u potvrđene dosege iznad.
