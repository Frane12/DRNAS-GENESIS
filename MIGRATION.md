# Migracija GENESIS-a

Ovo je početni javni korak migracije. Puni Git bundle pripremljen je u radnom okruženju, ali nije još prenesen na GitHub. Ne smatrajte trenutačni podskup samostalnom instalacijom.

Za dovršetak, preuzmite pripremljeni DRNAS-GENESIS.bundle na računalo s Gitom. Repozitorij već ima vlastiti početni commit. Sačuvajte ga i uvezite povijest bundlea bez force pusha:

```sh
git clone https://github.com/Frane12/DRNAS-GENESIS.git
cd DRNAS-GENESIS
git fetch /putanja/do/DRNAS-GENESIS.bundle refs/heads/main:refs/remotes/import/main
git merge --allow-unrelated-histories -X ours --no-edit import/main
git push origin main
```

Pregledajte javnu distribuciju izvora, ugniježđenih arhiva i prava na njih prije prijenosa. Dva velika osnovna ZIP-a 0.32.0 nisu u bundleu; čuvaju se odvojeno. Nije dodana nova licenca. Nakon uvoza ažurirajte status migracije u README-u i izvršite funkcionalne testove.
