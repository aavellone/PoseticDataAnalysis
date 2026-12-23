# Audit della versione 2.0.0 (R + Python)

Data: 2026-12-10.

**Stato delle correzioni**: A1, A2, B1, B2, C1 e il Bug 1 di A4 sono **corretti** (v. le note "CORRETTO" nelle rispettive sezioni).
Tutti gli altri punti sono ancora aperti.

## Metodo

1. **Riferimento indipendente "a forza bruta"** in R puro, scritto dalle definizioni (nessuna chiamata
   al pacchetto): chiusura transitiva, coperture, up/down-set, meet/join, enumerazione di tutte le
   estensioni lineari, MRP, separazioni, estensioni lessicografiche.
2. **Poset casuali**: 400 poset (1–7 elementi) per le funzioni strutturali, 600 relazioni casuali per i
   test di proprietà, 250 poset per LE/MRP/separazioni/valutazioni, 30 per Bubley–Dyer.
3. **Oracolo CRAN 1.1.1** ricostruito in una libreria isolata, per classificare ogni differenza
   (bug vecchio / bug nuovo / cambiamento di interfaccia).
4. **Python**: ripetute le verifiche principali sul binding (stesso core C++).

## Esito: cosa è corretto

Nessun errore su: `DominanceMatrix` (tranne `LinearPOSet`, v. B3), `CoverMatrix`, `OrderRelation`,
`CoverRelation`, `IncomparabilityRelation`, `Dominates`, `IsDominatedBy`, `IsComparableWith`,
`IsIncomparableWith`, `UpsetOf`/`DownsetOf` (anche multi-elemento), `IsUpset`/`IsDownset`,
`ComparabilitySetOf`, `IncomparabilitySetOf`, `POSetMaximals`/`Minimals`, `IsMaximal`/`IsMinimal`,
`POSetMeet`/`POSetJoin`, `DualPOSet`, `LiftingPOSet`, `POSetFromDominance`, `POSetFromCover`,
`IsReflexive`, `IsSymmetric`, `IsAntisymmetric`, `IsTransitive`, `IsPreorder`, `IsPartialOrder`,
`TransitiveClosure`, `ReflexiveClosure`, `ProductPOSet`, `LexicographicProductPOSet`,
`LinearSumPOSet`, `DisjointSumPOSet`, `IntersectionPOSet`, `CrownPOSet`, `LEGenerator`/`LEGet`
(anche a blocchi), `ExactMRP`, `ExactSeparation` (5 tipi), `ExactEvaluation`, `LexMRP` (fuori
diagonale), `LexSeparation` (nvar ≥ 2). Le funzioni Fuzzy coincidono con la 1.1.1 e sono coerenti tra
loro (custom = MinMax / Probabilistic; vertical/horizontal corretti).
Bubley–Dyer: campiona solo estensioni valide, il seme riproduce i risultati, l'errore scende come 1/√N
(nessuna distorsione).

---

## A. Risultati sbagliati (silenziosi)

### A1. `IsExtensionOf` sbaglia se i due poset elencano gli elementi in ordine diverso — *anche in 1.1.1, anche in Python*
```r
el <- c("a","b","c")
p  <- POSet(el,      matrix(c("a","b"), ncol = 2))
q  <- POSet(rev(el), matrix(c("a","b"), ncol = 2))   # stesso poset
IsExtensionOf(q, p)   # FALSE, atteso TRUE
q2 <- POSet(c("b","a","c"), matrix(c("a","b","a","c"), ncol = 2, byrow = TRUE))  # estensione vera
IsExtensionOf(q2, p)  # FALSE, atteso TRUE
```
Causa: `cpp/.../poset.cpp:1111-1141`. Controlla che i nomi coincidano, poi confronta
`upset_bits_[v]` per lo **stesso indice interno** `v` nei due poset. Gli indici dipendono però
dall'ordine di inserimento degli elementi. Serve la mappatura nome → indice.

**CORRETTO.** In `POSet::IsExtensionOf` gli elementi vengono ora abbinati per nome, usando solo metodi
virtuali. `BinaryVariablePOSet::IsExtensionOf`, invece di lanciare un'eccezione contro un POSet
generico, usa la versione generica. Costo:
- O(n²/64) se gli elementi sono nello stesso ordine (percorso veloce, invariato);
- O(|≤|) se l'ordine è diverso (si visitano solo i bit a 1);
- O(n²) solo se l'altro poset è un `BinaryVariablePOSet`.

Benchmark su un poset di 1600 elementi con 672 400 relazioni:
- stesso ordine: 0.065 ms;
- ordine diverso: 0.74 ms (prima il risultato era sbagliato).

Verificato su 500 coppie casuali con ordini di inserimento diversi (361 estensioni, 139 no), in R e in
Python. Test di regressione in `python/tests/test_cran_api.py`.

### A2. `LexSeparation` con una sola variabile restituisce `NaN` — **regressione** (la 1.1.1 è corretta), anche in Python
```r
LexSeparation(1, 4)$symmetric   # NaN fuori diagonale; 1.1.1: |i-j|
```
Causa: `cpp/.../separation.cpp:92`, `if (u_k2 <= k_vars - 2)` su interi **senza segno**. Con
`k_vars = 1`, `k_vars - 2` va in underflow (≈ 2^64), la condizione diventa vera e produce
`1/0 · 0 = NaN`. La 1.1.1 usava `double` (`k2 <= k - 2`, cioè `<= -1`, falso).

**CORRETTO.** La condizione ora è `u_k2 + 2 <= k_vars`: stessa condizione, senza sottrazione su interi
senza segno. Verificato per m = 1…6 su tutti e 5 i tipi; i casi con nvar ≥ 2 sono invariati. Test di
regressione in `python/tests/test_cran_api.py`.

### A3. `DominanceMatrix(LinearPOSet(...))` ha la **diagonale a 0** — *anche in 1.1.1, anche in Python*
Tutti gli altri costruttori (POSet, Product, Dual, Fence, Crown, …) hanno la diagonale a 1, come dice
la documentazione ("weakly dominates ≤"). `OrderRelation` e `ExactMRP` dello stesso poset sono invece
riflessivi. Causa: `cpp/.../linear_poset.cpp:52-67` riempie solo la parte strettamente triangolare.
Il valore non è usato internamente dal C++: incide solo su ciò che l'utente fa con la matrice.

### A4. `FirstOrderDominanceAnalysis`: Bug 1–4 di `ANALISI_PROBLEMI.md` — già confermati, ancora aperti
Valgono solo per la 2.0, perché la funzione non esiste in 1.1.1.
- Bug 1: `global.approx.corr` (`R/R/FirstOrderDominanceAnalysis.R:362`). **CORRETTO.** Il denominatore ora sottrae la diagonale
  effettiva, `sum(diag(delta))`, invece di `nrow(delta)`.
  - Con le metriche Mann-Whitney la diagonale vale 0.5, e il vecchio indice era sovrastimato di un fattore (k−1)/(k−2), con k
    il numero di gruppi: ×2 con 3 gruppi, ×1.5 con 4, ×1.25 con 6.
  - Per `Dominance` il risultato è invariato.
  - Verificato su 450 casi casuali (3 metriche, da 2 a 6 gruppi).
  - Rimossa anche la funzione C++ `AnalyzeFOD`, con la sua struttura `FODAnalysis`: non era usata da nessun wrapper, aveva lo
    stesso errore e duplicava il post-processing R con regole diverse. Il file `first_order_dominance_analysis.cpp` è eliminato;
    l'header resta per `MinMaxTransitiveClosure`.
- Bug 2: la soglia alpha 0.99 diventa 0.365 (`:379-382`).
- Bug 3: frequenze non normalizzate.
- Bug 4: `Dominance` senza tolleranza (`function_linear_extension_dominance.cpp:97`).

---

## B. Compatibilità con la CRAN 1.1.1 (codice degli utenti che si rompe)

| # | Cosa cambia | Effetto sul codice esistente |
|---|---|---|
| B1 | `DominanceMatrix`, `CoverMatrix` (e quindi tutte le matrici dei costruttori) restituiscono **interi 0/1** invece di **logici** | **silenzioso**: `el[Z[, "e"]]` usa 0/1 come *indici* e restituisce elementi sbagliati; `which(Z)` va in errore; `Z & W` funziona ancora. La documentazione dice ancora "boolean matrix". **CORRETTO**: di nuovo matrici logiche (`rwrapper_poset_properties.cpp`). Le funzioni Fuzzy\* ora accettano anche matrici logiche (`ToDoubleMatrix` in `rwrapper_conversion.h`), con risultati identici all'input numerico: nella 1.1.1 andavano in errore. |
| B2 | `ExactMRP()` restituisce `$mrp` invece di `$MRP` | **silenzioso**: `ExactMRP(p)$MRP` è `NULL`. (`BubleyDyerMRP` usava già `$mrp`: la 2.0 è più coerente, ma rompe.) **CORRETTO** (alias deprecato): il risultato ha classe S3 `ExactMRPResult`; `$MRP` e `[["MRP"]]` restituiscono la matrice con un warning di deprecazione, una sola volta per sessione. `names()` resta `c("mrp","n")` e `print` mostra la lista come prima. L'alias va tolto in una release futura. |
| B3 | Separazioni/Fuzzy/Lex: da `type, ...` a `types = c(...)` | `type = "x"` funziona ancora (match parziale), ma la chiamata posizionale `ExactSeparation(p, NULL, "symmetric", "vertical")` dà errore *unused argument*. Coinvolge 9 funzioni. |
| B4 | `OptimalBidimensionalEmbedding`: `lpomStrategy` inserito in **3ª posizione** | Una chiamata posizionale con `output_every_sec` come 3° argomento ora va a finire in `lpomStrategy`. |
| B5 | `CrownPOSet`: l'ordine degli elementi cambia (a1,b1,a2,b2,… invece di a1,a2,…,b1,b2,…) | Stesso poset, ma righe e colonne di tutte le matrici sono in un ordine diverso. |
| B6 | `POSetMeet`/`POSetJoin` senza soluzione: `""` diventa `NA` | Scelta voluta: va scritta nel NEWS. |
| B7 | Bubley–Dyer: con lo stesso seme i campioni sono diversi da quelli della 1.1.1 | I risultati pubblicati con la 1.1.1 non si riproducono più numero per numero: va scritto nel NEWS. |

---

## C. Gestione degli errori e usabilità

- **C1 (Bug 5, solo R)**: i messaggi vengono troncati all'ultimo `:`. Caso reale:
  `LinearSumPOSet(p, POSet(c("a","z")))` produce l'errore **"a"**, mentre il messaggio C++ è
  "POSets are not disjoint! Overlapping element: a". La 1.1.1 dava un messaggio leggibile, quindi qui
  la 2.0 è peggiorata. Stesso schema in circa 64 file R.
  **CORRETTO.** Una funzione interna, `.clean_cpp_error()` in `R/R/00package-exports.R`, toglie solo:
  - il prefisso `file.cpp:riga:` aggiunto da `MyException`;
  - una eventuale etichetta interna iniziale (`RConvert::ToInt - `, `Intersection error: `, …).

  È usata nei 64 file al posto dello `strsplit`, e anche in `BLSDominance`,
  `BidimentionalPosetRepresentation` e `FirstOrderDominanceAnalysis`, che mostravano il prefisso grezzo.

  Verificato su tutti i 164 messaggi d'errore del C++ (core e wrapper R): nessun testo del messaggio va
  perso rispetto a prima, e quelli che prima erano puliti restano identici. Ora i messaggi completi
  sono, per esempio, "POSets are not disjoint! Overlapping element: a" e "…comparability x:1 <= x:2".
  **Anche in Python.** I messaggi non erano troncati, ma mostravano il prefisso grezzo
  (`src/core/poset.h:200: POSet Error: …`). Ora `TranslateException()` (`python/src/pywrapper/py_common.h`)
  applica la stessa regola, implementata in C++ in `python/src/pywrapper/py_error_message.h`, senza regex.

  Verificato che R e C++ diano risultati identici su 20 669 messaggi (i 164 reali, con e senza prefisso,
  più 20 000 stringhe casuali). Il messaggio core "POSet error: a duplicated!" è diventato
  "element 'a' is duplicated.". Test di regressione in `python/tests/test_cran_api.py`.
- **C2 (anche in 1.1.1)**: se una funzione passata a `ExactEvaluation`/`BuildBubleyDyerEvaluationGenerator`
  restituisce una matrice con **solo** i colnames (o solo i rownames), si ottiene un errore interno
  incomprensibile: *"STRING_ELT() can only be applied to a 'character vector', not a 'NULL'"*.
- **C3 (anche in 1.1.1)**: in `ExactEvaluation`/`BubleyDyerEvaluation` con più funzioni, tutti i
  risultati si chiamano `"RFunction"`, quindi `res$RFunction` restituisce solo il primo
  (`R/src/linear_generator_wrapper.cpp:297`).
- **C4**: con `types = c("symmetric","symmetric")` l'output contiene voci duplicate (Exact/BD/Fuzzy
  Separation).
- **C5**: `BuildBubleyDyerEvaluationGenerator` e `BuildBubleyDyerSeparationGenerator` richiedono
  `seed` (nessun default), mentre `BubleyDyerMRPGenerator` e `LEBubleyDyer` hanno `seed = NULL`.
- **C6**: `BinaryVariablePOSet(c("a", NA))` è accettato; `POSetFromDominance` non controlla che i valori
  siano 0/1 (qualsiasi valore > 0 diventa una relazione); in FOD un gruppo che si chiama "G1" può
  entrare in conflitto con i nomi delle classi collassate (`G1`, `G2`, …).

## D. Documentazione che non corrisponde al codice (anche in 1.1.1)

- **D1** `Dominates(p, a, b)`: la documentazione dice "checks whether a ≤ b", ma la funzione restituisce
  **b ≤ a**, cioè a domina b (il comportamento è quello giusto per il nome).
- **D2** `FencePOSet`: la documentazione dice "upFirst (the first element dominates the second)", ma
  con `upFirst` si ottiene x1 ≤ x2 (il secondo domina il primo).
- **D3** `FuzzyInBetweenness*`: la documentazione dice `[i,j,k] = finb(p_i < p_j < p_k)`, ma nel codice
  l'elemento **intermedio è il terzo indice**: `asymmetricLower[i,j,k] = T(d(i,j), d(i,k), d(k,j))`,
  cioè p_i ≤ p_k ≤ p_j, e `asymmetricUpper = aperm(asymmetricLower, c(2,1,3))`. La terza dimensione
  non ha dimnames. Va deciso se correggere la documentazione o la disposizione dell'array (verificare
  sul paper Fattore et al. 2024).
- **D4** `LexMRP`: la diagonale vale **0**, mentre `ExactMRP`/`BubleyDyerMRP` hanno diagonale **1**.
- **D5** Python: il docstring del modulo dice che l'API "mirrors the CRAN R package", ma le firme sono
  diverse.
  - `quali` invece di `types`.
  - `ExactSeparation` non ha "vertical"/"horizontal".
  - `ExactEvaluation` riceve nomi di metriche invece di funzioni.
  - `LinearSumPOSet` riceve una lista.

  Non è un bug di calcolo, ma la frase è fuorviante.

---

## Priorità proposta

1. ~~**A1, A2**~~ (risultati sbagliati, core, R+Python): corretti.
2. ~~**B1, B2**~~ (rotture silenziose della compatibilità): corretti. Nel NEWS vanno indicati la deprecazione di `$MRP` e
   il fatto che le Fuzzy\* accettano matrici logiche.
3. **A4** (bug FOD): ~~Bug 1~~ corretto. Bug 2–4 **in sospeso**: cosa debba calcolare la FOD dopo la parte C++ va deciso con i coautori. ~~C1~~ corretto.
4. **A3, C2, C3, D1–D4**: correzioni piccole.
5. **B3–B7, C4–C6, D5**: NEWS e documentazione.

Gli script di verifica stanno nella scratchpad della sessione e si possono trasformare in test
`testthat`/`pytest` permanenti.
