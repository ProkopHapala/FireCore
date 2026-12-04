# Design: hladký opposite-spin (párovací) potenciál v eFF

Závazné zadání (Prokop). Při další práci na eFF se řiď tímto dokumentem.

## Dva oddělené cíle. Nemíchat!

| | Cíl | Stav |
|---|---|---|
| **A (teď)** | **Numerika e-e potenciálu.** Opposite-spin člen má být hladký, bez singularit a 0/0, dobře podmíněný. Elektrony s opačným spinem mají v H2O držet v párech a relaxace má potřebovat **srovnatelně málo iterací jako model e2** (stovky až nízké tisíce, ne desítky tisíc). | probíhá |
| **B (později)** | **Chemie (geometrie vody, O–H, H–O–H).** Ladí se jinými parametry: poloměr core elektronů ve frozen core, později parametry ECP. | **teď neřešit** |

- Rozbitá geometrie vody **není** argument proti tvaru párovacího členu. Je to cíl B.
- **Neověřujeme ani neopravujeme Su-Goddard Hamiltonián** jako celek (H2, CH4, …). To není cíl.
- **ECP nepoužíváme.** Tomáš používá **frozen core** (core Gaussián na jádře přes `aPars`, Pauli volání se `spin=0`).

## Co se nemění
- **Same-spin repulze**: zůstává papírová Su-Goddard (větev `spin>=0` v `addPauliGauss_New`), nesahat na ni.
- Parametry opposite-spin a same-spin členu jsou **nezávislé**. Je to vědomá volnost (méně ab-initio, ale lépe laditelné).

## Požadavky na opposite-spin člen (glue)
1. **Hladký a jednoznačný** v celém prostoru (r, si, sj), včetně bodu splynutí (r=0, si=sj). Limita nesmí záviset na směru.
2. **Přitažlivý s jediným minimem** v bodě splynutí a při stejných velikostech. **Žádná bariéra** (klasický elektron netuneluje, bariéra = výsledek závislý na cestě, což je problém papírové verze).
3. **Dobře podmíněný**: křivost v minimu srovnatelná s ostatními členy, žádná nano-studna.
4. **Volná síla K** (jeden parametr), nezávislá na same-spin parametrech.
5. **Žádný „milostný trojúhelník“**: konfigurace 2 up + 1 down, kde down „sdílí“ oba up, musí být nevýhodná. Má se rozpadnout na pořádný pár a osamělý up. Same-spin repulze má vždy převážit, aby se dva elektrony se stejným spinem nikdy nesešly na jednom místě.
6. **Bez bookkeepingu**: žádné předem určené dvojice partnerů. Všechno musí plynout z párového potenciálu (aby šlo simulovat i nepárové elektrony, např. ostřelování materiálu).

## Referenční model e2
- e2 = pár jako jeden orbital (`espin=0`, `echarge=2`). Je hladký a rychle konverguje. **Je to měřítko pro cíl A.**
- Spin-pár model musí vždy dát **podobný výsledek** (geometrii) a **srovnatelně rychlou konvergenci** jako e2 se stejnými meziorbitálovými členy.
- Pokud pár zůstane přesně pohromadě a glue v bodě splynutí nemá gradient, mělo by platit `E_páry = E_e2 + N_párů · E_glue(splynutí)` a geometrie by měly být totožné. To je přísný test.

## Zjištěno (stav k 2026-12, detaily v `tests/tEFF/tutorial_pauli_optimizers.md`)
- Tomášova glue `−rho2·ΔT·S22/(S22−1)·(si²+sj²)` má v bodě splynutí 0/0 s limitou závislou na směru (−8.16 vs −16.3 eV). Spike v grafu je artefakt `r²+1e-8`. Z toho plyne zbytkové chvění elektronů a to, že spin-páry nikdy nezkonvergují.
- Opraveno: chybějící derivace faktoru `(si²+sj²)` podle velikostí (síly na velikosti byly nekonzistentní s energií).
- e2 konverguje za ~500–2000 evaluací (L-BFGS / FIRE s autoMass). Spin-páry s glue modelu 1 nekonvergují ani za 20 000.

## Výsledek kola 1 (`tutorial_pauli_opt.py pairs_design`)
- **Kandidát: model 3, `E = K·S22ⁿ`, n=4, K=−0.3 Ha** (n=4 protože úzká glue neničí tetraedricitu cross-attrakcí, viz tutorial_pauli_optimizers.md sec.6; n=2 taky prochází testy cíle A) (= −8.16 eV v bodě splynutí, stejné jako Tomáš).
  - Hladký, jedno minimum, žádná bariéra.
  - Konvexní v S22 (n>1), takže sdílení partnera se nevyplácí. Konkávní `S/(1+S)` (model 2) sdílení podporuje.
- H2O: spin-páry konvergují za ~300–3000 evaluací (poměr vůči e2 0.3–1.8). Partneři jsou přesně pohromadě, same-spin S22 ≤ 0.04.
- **Minimum e2 je přesně minimem spin-pár modelu**: start z e2 výsledku → 1–4 evaluace, RMSD 0, `E_páry = E_e2 + 8·K` na 1e-5 eV.
- **Rozbité páry (náhodně až 0.8 Å) se samy spojí** za 450–900 evaluací (model 1: nekonverguje).
- Kritérium „RMSD vůči e2 ze stejného startu“ je špatné: krajina (cíl B) má víc minim a každá reprezentace může skončit v jiném. Nahrazeno testem „e2 minimum je minimem párů“ a testem „rozbité páry se spojí“.
- **Otevřené: test „Li“** (Z=3, 2 up + 1 down) **selhává pro všechny modely, i úplně bez glue**. Oba up skončí na jádře na sobě se stejnou velikostí. To je same-spin bod splynutí (0/0 v ΔT, konečné plató). Je to vlastnost papírové same-spin větve, ne glue. Čeká na rozhodnutí, zda se same-spin smí upravit.

## Test plán pro cíl A
1. **Trojúhelník** (jen e-e členy): up v ±a, down skenovaný mezi nimi → E(x) musí mít minimum u kraje (pár), ne uprostřed. A atom s Z=3 a 2 up + 1 down → relaxace musí skončit pár + osamělý up.
2. **H2O dimery (dimer_90, dimer_good), spin-páry vs e2** se stejným modelem: počet evaluací do |F|<1e-3, max vzdálenost partnerů, max same-spin S22, RMSD atomů mezi spin-pár a e2 výsledkem, rozdíl energií oproti očekávané konstantě.
3. Kritéria úspěchu: konvergence ≤ ~1.5× evaluací e2, partneři < 1e-3 Å, RMSD < 0.01 Å, žádné same-spin slití.
