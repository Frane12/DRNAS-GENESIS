# Discovery 2 · snimka numeričkog pokusa

[Izvod i postupak](../../PHYSICS_FIRST_DISCOVERY_2.md) · [registar](registry.json) · [model](frozen.json) · [neovisni audit](campaign-audit.json) · [sve pogreške u %](errors.csv) · [sirovi podaci](discovery-2.zip)

Za svježu provjeru preuzmite sve datoteke iz istog commita. Iz korijena repozitorija pokrenite

```sh
set -eu
ns=research/navier_stokes/teorija_polja/ns_research
unzip "$ns/replays/0.41.27/discovery-2.zip" -d mjerenje
python3 "$ns/engine/stroj.py" audit-discovery mjerenje/campaign
python3 "$ns/discovery_registry.py" mjerenje/campaign mjerenje/cartesian mjerenje/registry-check.json
cmp mjerenje/registry-check.json mjerenje/registry.json
```

Arhiva uključuje potpunu kampanju s 31 kratkom putanjom, trima prognozama do prvih udvostručenja s kontrolama, neovisni audit, ponovljeni kartezijski panel i registar. U mapi `pilot` ostaju izvorne grublje čestične kvadrature s upozorenjima prije povećanja mreže. One služe samo za usporedbu rezolucija. Apsolutne putanje u zapisu pokretača opisuju okruženje u kojem je nastao. Provjera čita datoteke iz raspakirane mape.

Na svim kratkim prijenosima početno polje za učenje je f. Model `combined` odabran je iz početnog dijela njegove putanje. `slope` je odvojena dijagnostika s prethodnim stvarnim Z″ i bez korekcije na prvom koraku. Aktivna prognoza je R₀. U `errors.csv` stupci pogrešaka uvijek su 100 puta relativna norma L². `cartesian` označava izvorni rez iz verzije 0.41.26. Skup `short` koristi kraći horizont i rez u fizičkim osima polja. Sve su to konačna mjerenja na torusu.

Izvorni kod, konfiguracija, spremljene veličine i formule vezani su otiscima u manifestu. Mala razlika verzije numeričke biblioteke može promijeniti posljednje znamenke i redoslijed gotovo izjednačenih kandidata. Reprodukcija koja ne odgovara spremljenom pokusu prekida provjeru. Globalna regularnost svih podataka ostaje OPEN.
