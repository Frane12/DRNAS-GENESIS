# Plan prije pokusa

Ponoviti isti početni podatak `theta/evolve.py` na B, B s pola vremenskog koraka, C i B s pomakom mreže. Za svaki integracijski korak vrijedi puni Lerayev Galerkinov operator bez vanjske sile. Na svim spremljenim vremenima izračunati tlak iz punog Poissonova produkta i sve norme do kubičnog polja q na proširenoj mreži koja razdvaja sve modove potrebne za šest potencija brzine. Pratiti tri prva dosega i svaki predznak Y, J i obnove, bez reseta povijesti. Integral i krajeve računati na neovisne načine. Uz logaritamski saldo spremiti stvarni Galerkinov ostatak u radu q, te njegovu razliku prema punoj NS jednadžbi.

Prognoza za ovaj slabo 3D podatak je da će kvadrat završavati do zaokruživanja, a logaritamski saldo nakon korekcije Galerkinova ostatka biti bolje zatvoren na pola koraka i gušćem prostoru. Nema pretpostavke pozitivnosti J ili 𝒥. Ako predznak ili ostatak variraju, zadržati sve vrijednosti i ne pripisivati dokaz beskonačnoj putanji.

Zasebna prognoza prije sedlastog pokusa je da će dva dovršena udvostručenja s vertikalnim početnim paketom blizu $(1/4,1/4)$ imati pozitivan integrirani $J$ i velike $X_j$. Držimo iste koeficijente paketa dok mijenjamo $a$, rez i korak. Puni 2D3C predložak evoluira od nule. Ako bilo koje udvostručenje ne postoji ili tlak promijeni predznak, spremiti stvarni rezultat.
