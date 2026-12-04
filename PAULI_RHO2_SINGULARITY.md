# Singularita v Pauliho členu pro opposite-spin elektrony (rho2)

**Proč elektrony nikdy nezkonvergují, proč potřebujeme absurdně malé dt, a proč energie pořád "utíká" dolů.**

*Dokument pro diskusi s Tomášem Zverinou. Všechna čísla jsou reprodukovatelná — viz sekce 9.*

> **OPRAVA (pozdější šetření, viz `tests/tEFF/tutorial_pauli_optimizers.md`):** tvrzení v sekcích 3, 6 a 10, že same-spin singularita `1/(1−S²)` je „nekonečná stěna, do které se nikdy nedostaneme“, **neplatí**. Same-spin větev obsahuje ΔT, takže při splynutí má konečné plató ≈ 9.4/s² eV a v bodě splynutí mělké lokální minimum. Velké elektrony se pak mohou slít. Navržená hladká glue (sekce 8, varianta „bez ΔT“, `iPauliGlueModel=2`) konvergenci opravdu odstraní, ale **rozbije geometrii vody** (O–H 1.2–1.6 Å, slévání lone pairů). Jako řešení proto nestačí.

---

## 1. Shrnutí (TL;DR)

1. Papírový vzorec Su & Goddard používá pro opposite-spin elektrony jmenovatel **`(1+S²)`** — regulární, konečný všude. Singulární jmenovatel `(1−S²)` má paper pouze u **same-spin** kanálu, kde je to správná fyzika (Pauliho vylučovací princip — same-spin elektrony se nesmí overlappovat).
2. Tomáš experimentálně přepsal opposite-spin větev na **`1/(S22−1)`** — singulární právě v místě maximálního overlapu. V kódu je zakomentovaná papírová verze a u parametru `rho2` vlastní komentář *"it is going to be changed for better performance"*.
3. Elektronové páry (spin-up + spin-down na stejné pozici) chtějí maximalizovat overlap → **systém se sám žene přímo k singularitě**. Rovnováha sedí na `S22 ≈ 0.9999`, tj. `|S22−1| ≈ 1e−4`.
4. Důsledek: párový mód má tuhost ~**10⁶ eV/Å²** (o 4 řády víc než chemická vazba, o 2 řady víc než cokoli jiného v systému). To vysvětluje najednou všechny pozorované symptomy: jitter floor, spikey nezávislé na dt, nutnost dt~0.005, nekončící drift energie.
5. **Důkaz že jde o artefakt a ne fyziku: energie je nespojitá v poměru velikostí.** Při přesně stejných velikostech je glue −8.16 eV, při mismatchi 0.2 % skočí na −16.24 eV. Skok o 8 eV při perturbaci o 0.001 Å není fyzika — je to pól.

---

## 2. Pozadí: symptomy, které jsme pozorovali

Během testování optimalizéru (autoMass + FIRE) na H2O dimeru a 15 vodách jsme konzistentně pozorovali:

- **Elektrony nikdy nezkonvergují**: zbytkové síly na elektronových DOF oscilují ~0.1–0.5 eV/Å donekonečna, i když síly na atomech jsou dávno < 10⁻⁴.
- **Energie po konvergenci atomů dál klesá** (~0.3 eV/dimer za 60k kroků) — elektrony se plazí dolů po téměř plochém údolí.
- **Nutnost extrémně malého dt ~0.005** pro stabilní integraci navzdory autoMass preconditioneru, který by měl cappovat efektivní tuhost.
- **Spikey sil Fmax ~ 3000–4500 eV/Å nezávislé na dt** (dt=0.1 i dt=0.6, kref=20 i 100) — tedy ne nestabilita integrátoru, ale reálné ostré rysy energetické plochy.
- Zbytková síla je koncentrovaná na **spinových partnerech v e2-párech** — dvojicích elektronů sedících téměř přesně na sobě (typicky 1e−6 Å od sebe), s mírně odlišnými velikostmi (např. 0.4725 vs 0.4766 Å).

Co jsme **vyloučili**: analytické síly jsou správné (shoda s numerickými derivacemi na 4 číslice), potenciál je hladký v běžných směrech, nejde o chybu v portu — origZ knihovna se chová stejně nebo hůř.

---

## 3. Papírové vzorce (Su & Goddard)

Z J. T. Su, W. A. Goddard III, *"Excited states and electron force field"*, PRL **99**, 185003 (2007) a *"The dynamics of highly excited electronic systems"*, JCP **131**, 244501 (2009):

```
E(↑↑) = [ S²/(1−S²) + (1−ρ)·S²/(1+S²) ] · ΔT      same spin
E(↑↓) =   ρ · S²/(1+S²) · ΔT                        opposite spin
```

kde ΔT je změna kinetické energie při antisymetrizaci, S overlap Gaussů, ρ = −0.2, plus scaling x̄ = 1.125·x, s̄ = 0.9·s.

### Kde se singularita v paperu bere a proč je fyzikální

Člen `S²/(1−S²)` v **same-spin** větvi pochází z normalizace Slaterova determinantu:

```
Ψ_Slater = 1/√(2−2S²) · (φ₁φ₂ − φ₂φ₁)
```

Když se dva same-spin orbitály stanou lineárně závislými (S→1), determinant degeneruje a normalizace diverguje. **Nekonečná energie při dokonalém overlapu same-spin elektronů je přesně Pauliho princip** — je to feature, ne bug. V praxi se do této oblasti nikdy nedostaneme, protože stěna roste do nekonečna už zdálky: measured přiblížení dvou same-spin elektronů (s=0.5) z r=0.5 na r=0.3 Å stojí +14 eV.

### Opposite-spin větev je v paperu regulární

Pro opposite spin **není žádná normalizační singularita** — tyto elektrony overlappovat smějí a mají (sdílený orbital = vazba / lone pair). Proto paper používá `1/(1+S²)` — konečné všude, při S→1 saturuje. Glue (přitažlivost, ρ<0) je konečná.

---

## 4. Tomášova experimentální modifikace

V `cpp/common/molecular/InteractionsGauss.h` (`addPauliGauss_New`, řádky ~646–663):

```cpp
if(spin<=0){
    //double invS22m1 = 1/( S22+1 );  // original formula from the paper
    //E       += - rho2*DT*S22*invS22m1;
    // ...

    // Experimental version
    double invS22m1 = 1/(S22-1);
    E       += - rho2*DT*S22*invS22m1*si2sj2;
    dE_dDT  += -(rho2*   S22 )*invS22m1*si2sj2;
    dE_dS22 += (rho2*DT      )*invS22m1*invS22m1*si2sj2;
}
```

A definice parametru (řádek 10):

```cpp
double rho2 = -0.15; // "This is a parameter same as rho but It is going to be changed
                     //  for better performance, it is only used for different spin 'attraction'"
```

Poznámky k notaci: v kódu `S22 ≡ S²` z paperu (overlap na druhou). Pro opposite spin platí `spin = spini·spinj = −1 < 0` — tj. **pároví partneři spadají přesně do této větve**.

Same-spin větev používá `1/(S22²−1)` — singularita tam (shodně s paperem) je neškodná, viz výše.

---

## 5. Proč je singularita v opposite-spin kanálu katastrofa

### 5.1 Systém se sám žene k pólu

Glue je přitažlivá a maximalizuje se při maximálním overlapu. Pároví partneři proto:
- sedí přesně na sobě (r → 0),
- vyrovnávají velikosti (si → sj), protože overlap pro r=0 závisí jen na poměru velikostí.

V tomto limitu:

```
denom = si·sj/(si²+sj²) → 1/2     (rovnost nastává právě pro si = sj)
S22   = 8·denom³·exp(−2r²/(si²+sj²)) → 1
(S22−1) → 0          ← PÓL
```

**Rovnovážná poloha páru leží přímo na singularitě**, která v papírové verzi vůbec neexistuje.

### 5.2 Naměřená diskontinuita — důkaz, že jde o pól, ne fyziku

Izolovaná dvoučásticová interakce (opposite spin, r=0, si=0.5 fixní, variace sj):

```
sj=0.400   Epaul = −16.12 eV
sj=0.495   Epaul = −16.32 eV
sj=0.499   Epaul = −16.24 eV   ← mismatch 0.2 %
sj=0.500   Epaul =  −8.16 eV   ← přesně stejné velikosti: SKOK o +8 eV!
sj=0.501   Epaul = −16.24 eV
sj=0.550   Epaul = −16.29 eV
```

Energie je **nespojitá v bodě si=sj**. Vlastní hodnota v tom bodě je konečná pouze proto, že čitatel DT→0 krátí jmenovatel v přesném limitním bodě (0/0 má konečnou limitu) — ale libovolně malá perturbace (mismatch velikostí o 0.001 Å) vyskočí z limity a energie skočí o 8 eV. Žádná fyzikální interakce se takhle nechová.

### 5.3 Tuhost nano-studny

Pro skutečné relaxované velikosti v H2O dimeru (si=0.4725, sj=0.4766):

```
denom  = 0.49998  →  S22(r=0) = 0.99989  →  (S22−1) = −1.1e−4
amplifikace derivací 1/(S22−1)² ≈ 8·10⁷
```

Separace partnerů v reálném dimeru:

```
dr = 0.001 Å  →  +490 meV     (tuhost ~ 10⁶ eV/Å²)
dr = 0.005 Å  →  +5024 meV
```

Pro srovnání — **kontrolní experiment se stejnými velikostmi** (si=sj=0.5, izolovaný pár): separace dr=0.005 Å stojí jen **+7 meV**. Vazba je uprostřed studny měkká; veškerá tuhost pochází z interakce mismatchu velikostí s pólem.

Pro referenci: chemická vazba O–H má tuhost ~30–50 eV/Å². Párový mód je ~**20 000× tužší** — a určuje dt pro celý systém.

### 5.4 Glue je size-independent — velikost elektronů nepomůže

Naměřeno při přesném coincidence (izolovaný pár):

```
s=0.25:  Ecoul=+65.0 eV   Epaul=−8.163 eV
s=0.5:   Ecoul=+32.5 eV   Epaul=−8.163 eV   ← glue konstantní!
s=1.0:   Ecoul=+16.2 eV   Epaul=−8.163 eV
```

Overlap v bodě r=0 závisí jen na **poměru** velikostí, ne absolutní — pól nezmizí pro žádnou velikost. (Naopak větší elektrony zhoršují crowding same-spin stěn mezi sousedy.)

### 5.5 Vysvětlení všech symptomů najednou

| symptom | vysvětlení |
|---|---|
| jitter floor, |Fe| ~ 0.5 donekonečna | pár se plazí k pólu — glue roste monotónně k singularitě, rovnováha neexistuje |
| energie klesá i po konvergenci atomů | tentýž drift — glue se prohlubuje, jak se velikosti vyrovnávají |
| dt ~ 0.005 nutné | tuhost 10⁶ eV/Å² párového módu limituje stabilitu integrace |
| spikey Fmax ~ 4000 nezávislé na dt | reálné ostré stěny okolo pólu, ne artefakt integrátoru |
| autoMass nepomáhá u párových módů | tuhost se mění o řády na sub-mikronové škále — secant odhad nestíhá; a u samotné rovnováhy diverguje |
| mírně odlišné relaxované velikosti partnerů (0.4725 vs 0.4766) | mismatch je jediná "regularizace", která drží energii konečnou — systém equilibruje těsně vedle pólu |

---

## 6. Co je fyzikálně správně

- **Same-spin singularita `(1−S²)`: OK, nechat.** Odpovídá paperu i Pauliho principu. Elektrony se do této oblasti nikdy reálně nedostanou — stěna je nekonečná už zdálky (14 eV / 0.2 Å je normální exchange scaling s poloměrem Gaussu, nic anomálního).
- **Opposite-spin: singularita je nefyzikální.** Opposite-spin elektrony se overlappovat smějí — perfect overlap je chemicky žádoucí stav (vazba, lone pair). Glue musí být v tomto bodě **konečná a hladká**, jako v paperu `(1+S²)`.

---

## 7. Otázky pro Tomáše

1. **Proč byla papírová verze `1/(S22+1)` nahrazena `1/(S22−1)`?** Byl to záměr kvůli nějakému konkrétnímu systému/fitu (H-můstky?)? Je změna dokumentovaná někde v poznámkách?
2. Všiml jsi si, že se tím singularita přesunula přesně do místa, kde páry sedí? Bylo chování u coincidence nějak testováno?
3. Je naměřená diskontinuita (−8.16 eV při si=sj vs −16.24 eV při mismatchi 0.2 %) kompatibilní s tím, jak byly parametry fitované? Fitoval jsi `rho2=−0.15` vždy s relaxovanými (mírně mismatchnutými) velikostmi?
4. Nejsou některé pozorované instability v minulosti (NaN, exploze sil, nutnost tiny dt) způsobené právě tímto?
5. Co je cílem: (a) vrátit papírovou verzi a přefitovat, (b) zjemnit singularitu se zachováním síly glue při malém overlapu, nebo (c) nechat a jen dokázat, že výsledky jsou robustní?

---

## 8. Návrhy řešení (k diskusi)

### Varianta A — návrat k paperu: `1/(S22+1)` pro opposite spin

```cpp
double invS22m1 = 1/(S22+1);
E += -rho2*DT*S22*invS22m1*si2sj2;
```
- plus: fyzikálně čisté, odvozené, konečné všude
- mínus: glue je slabší při velkém overlapu (saturace) → parametry se musí přefitovat (rho2, eConst); nejjednodušší test: funguje pořád H2O dimer / H-můstek?

### Varianta B — regularizace se zachováním asymptotiky

Zachovat sílu glue při malém a středním overlapu, ale zjemnit okolí S22→1:

```cpp
double invS22m1 = (S22 < 1.0-eps) ? 1/(S22-1) : -1/eps;   // cappnuté, nebo hladká náhrada
```
- plus: minimální změna chování pro běžné situace (S22 << 1)
- mínus: ad hoc, zavádí nový parametr eps, derivace nespojité pokud se neudělá hladce (např. racionální regularizace)

### Varianta C — fyzikální pohled: proč je silnější glue vůbec potřeba?

Pokud experimentální verze vznikla proto, že papírová glue byla příliš slabá na vytvoření párů/H-můstků, možná je problém jinde (např. chybějící e2 self-Coulomb terminus, který jsme opravili v portu — ten mění bilanci energií o ~27 eV/orbital a **mohl by změnit i to, jakou sílu glue je potřeba**). Stojí za zvážení přefitovat parametry s opraveným Coulombem a papírovou verzí.

---

## 9. Reprodukce měření

Všechna čísla lze zreplikovat (repo FireCore-zverina, větev Zverina):

```python
# Izolovaná dvoučásticová interakce — diskontinuita v poměru velikostí
import sys; sys.path.append('../../')
from pyBall import eFF as eff
eff.init(0,2); eff.getBuffs()
eff.epos[:,:]=0
eff.esize[0]=0.5; eff.esize[1]=0.501   # <- variovat
eff.espin[0]=1;  eff.espin[1]=-1
eff.eval()
print(eff.Es[3])   # Epaul
```

Klíčová měření provedená v tomto šetření:
- numerické vs analytické derivace: shoda na 4 číslice (síly jsou správné)
- drift energie po konvergenci atomů: −899.32 → −899.64 eV za 60k kroků
- dt scan: spikey Fmax ~ 3000–4500 při dt=0.1–0.6, kref=20–100
- separace partnerů: viz tabulky v 5.2/5.3

Další kontext: `PORT_eFF_optimization.md` (port + zálohy), `PHYSICS_DIFFS.md` (fyzikální rozdíly vč. e2 self-Coulomb), `tests/tEFF/tutorial_eFF_H2O.md` (didaktické experimenty).

---

## 10. Poznámka k same-spin stěnám (aby neznikl zmatek)

V průběhu šetření se objevila hypotéza, že hlavní tuhost tvoří same-spin Pauli stěny mezi sousedními elektrony (+14 eV při přiblížení 0.5→0.3 Å). Tato tuhost je **reálná a fyzikální** — ale odpovídá normálnímu scalingu overlapu (křivost ~ E/s², srovnatelná s ostatními členy) a sama o sobě problém nezpůsobuje. Anomální je pouze opposite-spin rho2 singularita popsaná výše. Obě věci je potřeba oddělit: same-spin stěny jsou důvod, proč jsou elektrony v přecpaných geometriích tužší než atomy — ale to řeší autoMass. Pól v rho2 je důvod, proč nic nekonverguje vůbec — a ten autoMass nevyřeší, protože tuhost u rovnováhy diverguje.
