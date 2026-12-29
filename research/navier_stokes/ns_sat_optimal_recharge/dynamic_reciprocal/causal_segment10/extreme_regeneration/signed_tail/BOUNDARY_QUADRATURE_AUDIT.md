# Kvadratura po stvarnom rubu maske — neovisna periodična kontrola

Referentni [izvorni test](periodic_check.py), commit `1cb05d136c4eb4fb34d352a3955aa2379765f0dc`. Koristimo iste F, Fbar, b, ν i interval [0,0.45], bez promjene polja. Ne pretpostavljamo da je neka kontrakcija nula u računu.

U četvrtini simetrije, α=2x, β=2y, R²=sin²α+sin²β, g=ZR/2. Za prag f stavimo k=2f/Z. Aktivna maska postoji za k<√2. Integriramo od α=asin√max(0,k²−1) do π/2, razdvajajući kod asin(min(k,1)); donji β je asin√max(0,k²−sin²α). Uz stvarne granice, transformacija α=l+(h−l)(1−cos(πs))/2 uklanja rubni korijen. Za svaku točku eksplicitno rekonstruiramo 64 predslike u izvornom periodičnom polju. Puni tenzor −G⊗u+2νAAᵀ kontrahira se s radijalnim i kutnim gradijentom testa. Za potpisani σ-član zasebno evaluiramo u·∇g. Ne postavljamo ih numerički na nulu.

| Prostorni Gauss po dijelu | Vremenski Gauss | Izravno | Obnova s rubom | Apsolutni defekt |
|---:|---:|---:|---:|---:|
| 12 | 24 | −0.014320995221416631 | −0.014320995227647140 | 6.231e−12 |
| 24 | 24 | −0.014320995246997190 | −0.014320995246997287 | 9.714e−17 |
| 32 | 32 | −0.014320995246997210 | −0.014320995246997398 | 1.874e−16 |

Pri zadnjoj kvadraturi rub je +0.020409881152943787, integrirani tlačni dio +5.9604e−21, miješani viskozni −9.9794e−19. Bez ruba defekt je reda 0.02041. Ovaj izračun je float64 provjera na poznatom periodičnom polju, **nije intervalna certifikacija niti PASS za N320/N352**. Izvorni pomaknuti 384² FAIL ostaje zabilježen. Pokrenuti `node periodic_boundary_tensor.mjs`.

## Preduvjet za prijenos na zamrznuti trodimenzionalni presjek t=0.03

Ne pokretati novu dinamiku i ne mijenjati prag 5e−7. Zadržati sve izvorne identitete i masku. Na osnovnoj periodičnoj domeni iz [spatial.py](../combined_audit/spatial.py) razdvojiti četiri pogreške: evaluaciju Fourierova polja, Lerayevu projekciju kapiranog donora, masku/kvadraturu i aritmetiku. Nije dovoljan samo lokalni cut-cell na g=F i |B|²=Z₀/U₀. Postoje i brzinski te mali-gradijentni rez, a kapiranje G prije projekcije nije trigonometrijski polinom.

Konkretan način odvajanja donorskog defekta, u konzistentnim prostornim sredinama: Y=proj_{|v|≤c} G (stvarni radijalni kap), P solenoidalni ortogonalni projektor. Mrežno kapiranje i FFT ne daju automatski egzaktne Fourierove koeficijente Y. Za stacionarni fiksni presjek i ortogonalni Fourierov rez Π_L na |k|≤L, ‖(I−Π_L)Y‖₂≤L⁻¹‖∇Y‖₂≤L⁻¹‖∇G‖₂ jer je projekcija na kuglu 1-Lipschitz i vrijedi Soboljevljev lanac. Za aproksimaciju Y_L s certificiranim koeficijentima na tom rezu vrijedi ‖P(Y−Y_L)‖₂≤‖Y−Y_L‖₂, a ortogonalnost daje kvadratni zbroj repa i pogreške koeficijenata. To nije nužno dovoljno oštra numerička ograda, no odvojena je od geometrijske kvadrature.

Za fiksan primalni G, projektirani donorski dio tenzora u bilanci je linearni funkcional `Y−Q` i Q, gdje je Q=(I−P)Y. Ako je zapis L(Y)=⟨Y−Q,V⟩−⟨Q,W⟩ s V,W određenim istom maskom i stvarnim gradijentom testa, vrijedi |L(Y)−L(Y_L)|≤‖Y−Y_L‖₂(‖V‖₂²+‖W‖₂²)^(1/2), po ortogonalnosti P i I−P. Sve norme moraju odgovarati istoj maski i normalizaciji; analogno za svaki potpisani dio posebno. Projekcijski ostatak se ne briše zato što okvirno odgovaraju dvije mreže.

Pri provjeri cut-cell koristiti intervale za sve granice, a u nerazvrstanim ćelijama volumen puta dokazanu širinu integranda. Potpisane ćelije zadržati; ne rezati ih samo na pozitivno. Tek nakon odvojene certifikacije svih pogrešaka usporediti oba polja s izvornim gateom. Nema novog 3D rezultata u ovom zapisu. Globalna regularnost i gornja log-log ograda ostaju otvorene. ¾D₃ netaknuto.
