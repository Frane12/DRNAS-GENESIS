# CORE HANDOVER — puni 144³ Hessian bez gomilanja tenzora u RAM-u

FIZIKA FIRST. Ne mijenja se 3DNS evolucija, ν, Fourierov rez, tlak, pad kvadrature, početno polje, čestice niti potpisani izvori. ¾D₃ netaknuto; GLOBAL REGULARITY OPEN.

## Problem i rješenje

Dva pokretanja punog handovera završila su signalom −9 pri 144³ detaljnoj dijagnostici (nakon svih 21 integriranog čvora). Iz samog signala nije dokazan OOM, ali se pokazalo da je memorijski raspored bitan. Stari frame odjednom drži pune deveterokomponentne tenzore A, H, ∇ρ, ΔA, A_t, ∇ω i simetričnu kopiju. Na padded 192³ jedna realna komponenta u float64 ima oko 54 MiB. Novi `balances_lowmem.py` računa iste kontrakcije, ne zadržava cijele ∇ρ, ΔA, A_t ili ∇ω istodobno; struja jedan redak/element kroz iste FFT-ove i akumulira potpisani rezultat. Nema FP32, aproksimacijskog ni nižeg Fourier rezanja. Isto za potpisani tlak, blizu/daleko, ostatke, trzaj, disipaciju, produkciju i sve komponente.

Primjer: ∑_{ij} w_i(∂_jρ_i)w_j se akumulira po i,j; curlρ se akumulira po antisimetričnim parovima, (∇ρ)u po redovima; ΔA analogno. ∂_jω_m za svaki m daje transport B_m·u, disipaciju i doprinos T_ij=S_ijΣ_m∂_iω_m∂_jω_m. wᵀA_t w=wᵀsym(A_t)w. Izvodi su algebarski isti; mala razlika floating-point zbroja mjeri se. `responses` ponovno koristi fft(q), ne alocira neupotrebljeni `back` kad nema memorije. Cijeli H i puna distribucija tlaka ostaju izračunati na istom gp.

Odvojeni proces po jednom velikom čvoru potreban je zbog zadržavanja alokacijskih arena: test dva 144³ čvora u istom lowmem procesu prošao prvi, a drugi je prekinut signalom 137; drugi u svježem procesu prošao. `handover_run.py` usmjerava K5-144 detaljne čvorove u zasebne procese i zadržava originalni observer za stare 80/112 i druge rezultate. Usporedba SHA-256 ulaznih polja ostaje obavezna; cache novog observera provjerava vlastiti SHA-256. Nema prepisivanja starih certifikata. `sources()` uključuje novi modul u manifest. Stara kampanja može nastaviti iz istih hash-provjerenih putanja; puna kampanja nije proglašena PASS dok završi C→N→C, dodatne kontrole, manifest i audit.

## Provedene kontrole

- K5-80, t=.25 i .5: puni izlaz starog i novog observera uspoređen po svim numeričkim poljima, bez observer provenance hasha. Najveće apsolutne razlike 3.41e−13 i 9.10e−13; max |δ|/(1+max|staro|) 3.55e−15 i 1.105e−13. Neovisni `handover_audit.check_full` daje 1.00954e−10 i 8.51287e−10. Isto `shape=[108,108,108]`.
- K5-144, t=.25 i .5, neovisni procesi: `shape=[192,192,192]`, oba završila za oko 29 s bez resetiranja ili mijenjanja spremljenog ulaza. Neovisni `check_full` 4.32919e−10 i 1.62981e−9. Na t=.5 geometrijski DP +3137.33428293, tlak −2318.30066654, izravni DP +768.80483538; izvor prema C,N,O za DP sumirano +.77172934, −165.00370063, −2154.06869525. To su potpisi promjene proizvodnje, ne dodatna enstrofija. 
- PASS za oba detaljna čvora iste 144³ putanje i numeričku ekvivalenciju na N80. REFINE za puni campaign, konačnu prostornu konvergenciju i fizičku regeneraciju. Ne izvoditi globalni zaključak iz ovoga.

## Reprodukcija

`python runtime/core/integration/fluid3d/handover/balances_lowmem.py pokusi/ns-research/handover/K5-144 out-detail '[10]'` pa zasebno `'[20]'`. Standardni `python3 drnas.py --ns-research handover --seconds 3600 --out pokusi` od sada automatski koristi tu izolaciju za 144³ detalje. Testovi: `python .../test_handover_lowmem_compare.py reference_dir new_dir 010 020` (reference_dir ima stare 80³ detalje). Obje putanje ulaza se verificiraju SHA-256. Puna memorija povratnog kanala na 144³ je zasebna otvorena meta, nije uključena time što je detaljni Hessian prošao.
