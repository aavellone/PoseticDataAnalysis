# Note di regressione — confronto vs CRAN 1.1.1

Analisi di regressione della versione corrente (core C++20 condiviso R/Python)
contro l'oracolo **CRAN 1.1.1** (ultima release "vecchia", camelCase),
ricostruito e installato in una libreria R isolata. Confronto su input identici,
in aritmetica esatta dove deterministico.

## Esito sintetico
Nessuna regressione nella maggior parte delle funzioni. Trovati e gestiti i punti
seguenti. **Dove la versione nuova diverge dalla 1.1.1 è perché la 1.1.1 era
errata** (la nuova è matematicamente corretta), tranne il bug di `Bidim` che era
invece una regressione della nuova (già corretto).

---

## 1. `BidimentionalPosetRepresentation` — REGRESSIONE della nuova → CORRETTA
Vedi `BUGFIX_BidimentionalPosetRepresentation.md`.
`current_cols` usava `le` invece di `le_inv` (dimensionality_reduction.cpp:595).
`lossValue` errato. Corretto; ora byte-identico alla 1.1.1 su tutte le 24 priorità.

## 2. `OptimalBidimensionalEmbedding` — non-determinismo d'ordine → RESO DETERMINISTICO
- I **valori** (`allLoss`, `bestLossValue`, `bestRepresentation`) erano già corretti
  e identici alla 1.1.1. Il problema era solo l'**ordine** delle righe di
  `allLoss`/`variablesPriority` (accumulo multi-thread) e il tie-break del best
  (chi arriva primo), quindi non riproducibile.
- Fix: nuovo metodo `DimensionalityReductionResult::SortCanonicalAndPickBest()`
  (dimensionality_reduction.cpp), chiamato dopo il merge dei thread in
  `ExactDimensionalityReductionThreads`. Ordina (permutazione, loss) in ordine
  canonico di permutazione e sceglie il best come loss minima con, a parità, la
  permutazione lessicograficamente minima.
- Verifica: 5 run ⇒ ordine di `allLoss` identico; `bestVariablesPriority` stabile.
  **Non** era legato a Bubley–Dyer: puro effetto del parallelismo.

## 3. `BLSDominance` — BUG della VECCHIA 1.1.1 (la nuova è corretta)
- La 1.1.1 aveva **due** calcoli BLS incoerenti tra loro:
  - *interno* (usato da dimensionalityReduction/Optimal): `msi`/`qmsi` con
    `npup=2^(k-pop)-1`, `npdown=2^pop-1` → **cardinalità degli ideali** del
    reticolo booleano (LPOM Eq. 13'). Corretto.
  - *esportato* `BLSDominance` → `BruggemannLercheSorensenDominance()`: usava
    `popcount(v2 & ~v1)` ecc., cioè **differenze di bit (Hamming)**, non
    cardinalità di ideali. Errato e incoerente perfino col proprio dimred.
- Verifica numerica (cella profilo 1 vs 6, k=3): interna/nuova-assoluta = **0.8**;
  esportata-vecchia = **4/13 ≈ 0.3077**; nuova-relativa = **0.9**.
- La nuova `BLSDominance(type=…)` espone: `absolute` = Eq. 13' (= formula interna,
  usata da `Optimal`), `relative` = Eq. 13. **Nessuna modifica necessaria alla
  nuova**; aggiunto un commento chiarificatore in `binary_variable_poset.cpp`
  (`BLSDominanceAbsolute`).

## 4. `IncomparabilitySetOf` — BUG della VECCHIA 1.1.1 (la nuova è corretta)
- Poset `a<c, b<c, c<e, d<e`. In entrambe `ComparabilitySetOf(a) = {a,c,e}`, ma:
  - 1.1.1: `IncomparabilitySetOf(a) = {b,c,d,e}` ← include c,e già comparabili con a
    (contraddice sé stessa).
  - nuova: `{b,d}` ← corretto (`{a} ∪ {c,e} ∪ {b,d}` partiziona i 5 elementi).
- Nessuna modifica: la nuova è corretta.

## 5. `IsAntisymmetric` — BUG della VECCHIA 1.1.1 (la nuova è corretta)
- Su `OrderRelation(pos)` (ordine parziale riflessivo, 11 coppie identiche):
  1.1.1 → `FALSE` (errato); nuova → `TRUE` (corretto). Controprova su `{a<->b}`:
  entrambe `FALSE`.
- Nessuna modifica: la nuova è corretta.

## 6. `POSetMeet` (caso senza meet) — cambio di convenzione, mantenuto `NA`
- Meet di due minimali incomparabili (`a`,`b`): 1.1.1 restituiva `""` (stringa
  vuota), la nuova restituisce `NA`. `POSetJoin` identico.
- Decisione: si **mantiene `NA`** (semantica "non esiste" più corretta e idiomatica
  in R). Reversibile a `""` se si vuole parità stretta con la 1.1.1.

---

## Verificate identiche alla 1.1.1 (nessuna regressione)
Costruttori (`POSet`, `LinearPOSet`, `Product/Lexicographic/DisjointSum/LinearSum/
Intersection/Dual/Lifting`…), query/relazioni (`Dominates`, `UpsetOf`, `DownsetOf`,
`OrderRelation`, `CoverRelation`, `POSetJoin`, `IsMaximal/Minimal`,
`ComparabilitySetOf`…), chiusure (`ReflexiveClosure`, `TransitiveClosure`),
`ExactMRP`, `LEGet`, `ExactSeparation`, tutta la famiglia `Fuzzy*`
(`FuzzySeparation(MinMax/Probabilistic/min,max)`, `FuzzyInBetweenness*`),
`LexMRP`, `LexSeparation`.

## MCMC Bubley–Dyer
- Riproducibile a parità di seed entro ciascuna versione.
- Converge alla MRP esatta in entrambe (nuova: errore ∝ 1/√n verificato).
- Lo stream RNG **differisce tra versioni** (stesso seed ⇒ campioni diversi): è
  conseguenza attesa del rewrite ("processo"), non un errore; la correttezza
  statistica è preservata.

## Note cosmetiche (non errori)
- `DominanceMatrix`/`CoverMatrix`: 1.1.1 logico `TRUE/FALSE` → nuova numerico `1/0`
  (stesso contenuto).
- Chiavi di lista rinominate (es. `ExactMRP$MRP` → `$mrp`).
- Firme ampliate (`type`→`types` con default; `BLSDominance` con arg `type`).
- Messaggi d'errore riscritti (più chiari); nuove funzioni aggiunte (FOD,
  `POSetFromCover/Dominance`).
