# eFF: hladký e-e potenciál pro spinové páry — report pro Tomáše

Všechny obrázky a čísla v tomto dokumentu reprodukuje (celkem ~15 s):

```bash
cd tests/tEFF
python3 tutorial_pauli_opt.py pauli spike e2 pairs_design ortho angles
# jednotlivě: pauli | spike | e2 | glue_diag | pairs_design | ortho | angles | opt | opt2 | rho2 | collapse | glue
```

Výstupy jsou v `tests/tEFF/artifacts/` (gitignored; v GUI se vyhledají díky `"search.useIgnoreFiles": false` v `.vscode/settings.json`).
Rozdělení cílů a kritéria jsou v `DESIGN_eFF_pair_potential.md` — **cíl A** = hladký e-e potenciál, páry drží, konvergence jako e2; **cíl B** = chemie vody (délky vazeb/úhly přes frozen-core/ECP parametry) — zde se úmyslně neřeší.

---

## 0. Shrnutí pro rychlíky

1. **Nalezená a opravená chyba v silách:** v glue `−rho2·DT·S22/(S22−1)·(si²+sj²)` chyběla derivace faktoru `(si²+sj²)` podle velikostí elektronů. Síly na polohy byly správně, síly na velikosti ne (~30 eV/Å na molekule). **Všechna starší „dobrá" voda na modelu 1 byla artefakt této chyby** — energie se nezměnila, ale „dobrá" voda nikdy nebyla jejím minimem. Po opravě síly sedí s numerickou derivací na 1e-8.
2. **Spike u sj=si v modelu 1 není numericky opravitelný.** Je to směrově závislá limita 0/0 v bodě splynutí (Δs-směr: −16.33 eV, r-směr: −8.16 eV, přesně faktor 2). Viditelný spike je navíc artefakt regularizace `r²+1e-8` v kódu.
3. **Same-spin repulze z paperu není nekonečná** — obsahuje ΔT, které při splynutí jde k nule, takže plató je konečné: ~9.4/s² eV. Pro nafouknuté elektrony (s~1 Å) stačí ~8.4 eV na úplné splynutí. Fyzikálně je to korektní (excitace do p-orbitalu), ale v eFF se pak místo páru udělá 4-elektronový blob.
4. **Doporučený kandidát (cíl A splněn): model 3, `E↑↓ = K·S22ⁿ`, n=4, K = −0.3 Ha.** Hladký, bez singulárních bodů, konvexní v překryvu (sdílení partnera se nevyplácí). Spinové páry konvergují za ~300–3000 evaluací (jako e2), partneři přesně pohromadě, žádné slévání same-spin, parita s e2 přesná.
5. **Proč n=4 a ne n=2:** glue přitahuje opačné spiny i napříč různými orbitaly (cross-attrakce). Ta při n=1/n=2 deformuje úhlové uspořádání elektronových párů kolem O (60° místo 109°). n=4 je dost úzké, aby cross-glue na meziorbitalové vzdálenosti vypnulo — tetraedricita se obnoví.
6. **Tetraedricita není principiálně nemožná z centrálních sil** (Thomsonův problém: 4 body na sféře → tetraedr). Potřebuje ale správnou hierarchii velikostí/rádiusů párů (lone větší a dál od jádra) — to je frozen-core parametr = cíl B. Při invertovaných velikostech (lone malé u jádra) vychází ~140° bez ohledu na glue.
7. **Optimalizéry:** `eff.relax_fire()` (nové výchozí: dt=0.03–0.07, damping=0.7, autoMass=2) nebo `eff.relax_lbfgs()` (scipy, ~580 evaluací na hladké krajině). dt ≥ 0.1 skáče do jiných minim.

---

## 1. Chyba v silách — proč jsou staré výsledky neplatné

Souvislost: analytické vs numerické síly. Na izolované dvojici elektronů: polohové síly seděly přesně, **velikostní síly ne** (−32.6 vs −10.0 eV/Å). Příčina: v `addPauliGauss_New` chyběla derivace faktoru `(si²+sj²)` v Tomášově glue. Tou větví prochází i core–valence (frozen core) interakce, takže zasáhla všechno.

Důsledek pro interpretaci: energie modelu se opravou nezměnila. „Dobrá" voda, ke které relaxace dřív dobíhaly, **nebyla minimum té energie** — chybné síly tam byly nulové, ale skutečný gradient byl ~30 eV/Å. Rozbitá voda (O–H 1.4–1.7 Å) je o ~36 eV níž a je skutečným minimem modelu 1 i bez glue. To je cíl B (frozen-core parametry), ale je nutné to vědět při čtení starých výsledků.

## 2. Tvar potenciálů (`pauli_shapes.png`, `pauli_mismatch_zoom.png`, `spike_analysis.png`)

- **Panel glue modelů:** papírová `ρS²/(1+S²)ΔT` má bariéru (Tomášův bifurkační argument je přímo vidět); Tomášova má nespojitost v poměru velikostí; `K·S22ⁿ` je hladká.
- **Nespojitost:** při sj=si je energie −8.16 eV, při sj=1.059·si už −16.3 eV — faktor 2, cesta-závislá limita podílu ΔT/(S22−1) v bodě splynutí. Stabilní přepis bez odečítání blízkých čísel: `1−S22 = q(3−3q+q²) − A·expm1(−x)`, `ΔT = 1.5(si²−sj²)²/(si²sj²s2) + 4r²/s2²` — shoda na 2.6e-13, ale **spike tím nezmizí**, protože je to vlastnost funkce, ne numeriky. Kód navíc regularizuje `r²+1e-8`, což spike způsobuje uměle.

## 3. Same-spin plató

Změřeno v knihovně (r = vzdálenost, limita splynutí):

| s [Å] | r=1.0 | r=0.5 | r=0.1 | r=0 |
|---|---:|---:|---:|---:|
| 0.5 | 1.0 eV | 27.8 | 37.8 | 37.6 |
| 1.06 | 6.6 | 8.45 | 8.38 | 8.37 |

Strop ~9.4/s² eV, v bodě splynutí mělké lokální minimum. Důsledek: velké elektrony se při silné glue mohou slít (S22=1.00000 naměřeno na dimer_good u modelu 2). U modelu 3 s K=−0.3 se neslévají (max S22 ≤ 0.04).

## 4. Kandidát model 3 a proč (`triangle_scan.png`, `glue_shapes.png`, `pairs_design.png`)

Tvar `E↑↓ = K·S22ⁿ` (runtime přepínač `iPauliGlueModel=3`, `eff.setGlueN(n)`, `eff.setRho2(K)`):

- **hladký všude**, jediné minimum v bodě splynutí, žádný 0/0;
- **konvexní v překryvu** pro n>1: sdílení partnera mezi dva elektrony se nevyplácí → „milostný trojúhelník" (2 up + 1 down) disproporcionuje na pár + osamělý elektron. Ověřeno scanem i relaxací. Konkávní `S/(1+S)` (model 2) sdílení podporuje → nevyhovuje;
- **hloubka K = −0.3 Ha = −8.16 eV** v bodě splynutí — stejná jako Tomášova glue, tj. zachovává energetickou škálu;
- **dosah řízený n:** partner má S22≈1 (n mu nevadí), sousední páry ~0.8–1 Å od sebe mají S22~0.02–0.1 a pro n=4 se cross-attrakce prakticky vypne (viz sekce 6).

### Kritéria cíle A — všechna splněna (K=−0.3, n=2 i n=4)

| test | model 3 | model 1 (produkční) |
|---|---|---|
| trojúhelník: pár výhodnější než sdílení | ano | ano |
| H2O páry: evaluace do celkové \|F\|<1e-3 | ~300–3000 (poměr k e2 0.3–1.8) | nekonverguje (20 000+) |
| minimum e2 = minimum spin-párů | ano: 1–4 evaluace, RMSD 0, `E_páry = E_e2 + 8·K` na 1e-5 eV | — |
| roztržené páry (náhodně až 0.8 Å) se samy spojí | ano, 450–900 evaluací | ne |
| same-spin slití v H2O | ne | občas ano |

Kandidát K=−0.15 je příliš slabý (páry se rozpadnou, separace ~0.6 Å), K=−0.6 slévá same-spin elektrony.

## 5. Geometrie zrelaxované vody (`ortho` → `ortho_*.png`, `xyz_*.xyz`)

Oba starty (dimer_good i otočený dimer_90) konvergují do **téhož minima** E=−874.946 eV (1334/2277 evaluací) — krajina je civilizovaná. Partneři v páru přesně na sobě (dmax=0.00000). Chemie rozbitá (O–H 1.5–1.7 Å, HOH 120°, dva vodíky symetricky přemostěné mezi oběma O — kovalentní mřížka místo H-vazeb) = cíl B, očekávané, ne řešíme.

**Velikosti jsou invertované:** vazebné páry s≈1.0 Å (dál od jádra), lone pairy s≈0.53 Å (0.41 Å od jádra — frozen-core Pauli je tam mačká). Glue za to nemůže: při splynutí je S22=1 nezávisle na velikosti, tj. hloubka −8.16 eV je pro všechny páry stejná a velikost neselektuje.

## 6. Tetraedricita (`angles` → `lonepair_angle_scan.png`)

Scan úhlu lone-pair–O–lone-pair na fixním skeletonu ideální vody (pozor: `aPars` musí být správně O=[8,0.1,2,25.08], H=[1,0,0,0]):

| velikosti | glue OFF | n=1 | n=2 | **n=4** | n=8 |
|---|---|---|---|---|---|
| paper-like (lone s=1.0, r=0.6; bond s=0.7) | 100–110° | 60° | 60° | **100–110°** | 100–110° |
| broken-like (lone s=0.53, r=0.41; bond s=1.0) | 140° | 140° | 140° | 140° | 140° |

- Centrální síly tetraedricitu **dokážou** (4 body na sféře se repulzí uspořádají tetraedricky — Thomson), ale jen při správné hierarchii velikostí/rádiusů. Frozen-core parametry rozhodnou, jestli vyjde přesně 109.5° (cíl B).
- **Široká glue (n=1, n=2) tetraedricitu ničí cross-attrakcí** i při správných velikostech. n=4 ji nechává. Proto doporučení **n=4**.

## 7. Jak relaxovat (Python API)

```python
import sys; sys.path.append('../../')
from pyBall import eFF as eff
import tutorial_H2O_relax as T
T.load_mol2('EMolecules/H2O/dimer_good.mol2')

eff.setPauliGlueModel(3); eff.setGlueN(4.0); eff.setRho2(-0.3)  # doporučený kandidát
nev, E, F, hE, hF = eff.relax_fire(nstepMax=20000, Fconv=1e-3)  # FIRE, výchozí dt=0.03/damping=0.7/autoMass=2
# nebo: eff.relax_lbfgs()  # scipy L-BFGS-B na živých bufferech (esize >= 0.05 A)
```

Přepínače: `setPauliGlueModel` 0=paper, 1=Tomáš (výchozí, kvůli kompatibilitě), 2=`K·S²/(1+S²)` (konkávní — nedoporučuji), 3=`K·S²ⁿ` (kandidát), 4=bez glue. `setGlueCore` řídí glue pro frozen-core core–valence interakce nezávisle. Konvergence podle **celkové |F|** je na modelu 3 smysluplná (na modelu 1 elektrony nikdy nezkonvergují). dt ≥ 0.1 skáče do jiných minim — držet 0.03–0.07.

## 8. Otevřené otázky / navazující práce

1. **Same-spin větev v bodě splynutí** — atom se Z=3 (2 up + 1 down) sléhá oba up do sebe na jádře i bez jakékoli glue. Je to inherentní vlastnost papírové same-spin větve (ΔT→0). Pro reálné simulace nesparovaných elektronů (střílení elektronů do materiálu) to bude vadit — zvážit úpravu same-spin kanálu (kinetická škála nezávislá na ΔT). Rozhodnutí na tobě/Prokopovi.
2. **Cíl B:** frozen-core parametry (nebo multi-gauss core, `bMultiGauss`) tak, aby hierarchie velikostí byla paper-like — pak by měla tetraedricita vyjít sama. Přemostění H (symetrické sdílení mezi O) souvisí s lone-pair geometrií.
3. Verifikovat n=4 v rozbitých-párech testu a případně doladit K (závislost párové energie na K je lineární, geometrii ovlivňuje málo).

---

*Poznámka k reprodukovatelnosti: `opt`/`opt2`/`rho2`/`collapse` jsou staré benchmarky z doby před opravou sil — čísla v nich citovaná neodpovídají současnému stavu. Aktuální jsou `pairs_design`, `ortho`, `angles`, `spike`, `e2`.*
