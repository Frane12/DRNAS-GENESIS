# Reprodukcija MODAL-RADIAL-HELICAL50
[Objedinjeni izvod](../../findings/RAW-MODAL-RADIAL-HELICAL50.md). [Izvorni lokalni sažetak i SHA256](summary.json).
Python, numpy==2.3.5, scipy==1.17.0. Sačuvano šest izvornih Python skripti (isti Git blob SHA kao lokalni izvori); zajednički moduli deduplicirani. Iz istog direktorija:
```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python modal_audit.py results.json
python controls.py
python shell_audit.py shell_results.json
python critical_audit.py
python helical_audit.py
python birth_check.py
python validate_replay.py
```
Generiraju se puni JSON rezultati. Ponavljanje nije novi slijepi test. Odstupanje floating rezultata moguće na drugoj platformi. validate_replay provjerava broj slučajeva, identitete, ključne omjere prema arhivi i birth trend; nije intervalni PDE verifier. Originalni ZIP i puni lokalni JSON/logovi nisu preneseni, ali hashovi i ključni rezultati su spremljeni; CI arhivira stvarne nove rezultate. Status: R³ OPEN, native CORE NOT_RUN.
