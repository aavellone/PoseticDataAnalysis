# Bug fix — `BidimentionalPosetRepresentation` (loss errata)

## Sintesi
`BidimentionalPosetRepresentation` restituiva un valore `lossValue` **sbagliato**:
nel calcolo della loss costruiva l'insieme delle "colonne" usando l'estensione
lineare della priorità data (`le`) invece dell'estensione della priorità
**invertita** (`le_inv`). In pratica accoppiava l'estensione-x con sé stessa
anziché con la sua coniugata, quindi la rappresentazione 2D valutata non era
quella corretta.

- **Impatto:** `lossValue` errato (es. ~0.23 invece di ~0.06 su un caso a k=4).
  Le coordinate `x`, `y` e la colonna `error` della rappresentazione erano invece
  corrette (calcolate separatamente in `BuildBestProfileResults`).
- **Origine:** regressione introdotta nella riscrittura C++20. La versione
  CRAN 1.1.1 era corretta.

## Posizione
File (sorgente canonico del core, poi sincronizzato in `R/src/` e `python/src/core/`):

- `cpp/PoseticDataAnalysis/POSets/dimensionality_reduction.cpp`
  - funzione `BidimentionalPosetRepresentation(...)` — inizio a **riga 513**
  - costruzione di `le` / `le_inv` dalla priorità e dalla priorità invertita — **riga 590**
  - riga del bug — **riga 595**

Copie sincronizzate (stessa riga 595):
- `R/src/dimensionality_reduction.cpp:595`
- `python/src/core/dimensionality_reduction.cpp:595`

## La correzione

Riga 594–595, PRIMA:

```cpp
const std::vector<std::vector<std::uint64_t>> current_rows = { le, le_rf };
const std::vector<std::vector<std::uint64_t>> current_cols = { le, le_inv_rf };   // BUG: 'le'
```

DOPO:

```cpp
const std::vector<std::vector<std::uint64_t>> current_rows = { le, le_rf };
const std::vector<std::vector<std::uint64_t>> current_cols = { le_inv, le_inv_rf }; // FIX: 'le_inv'
```

### Perché `le_inv` è corretto
La rappresentazione 2D di un profilo assegna come coordinate `(x, y)` il rango
lessicografico secondo la priorità `P` (→ `le`) e secondo la priorità invertita
`reverse(P)` (→ `le_inv`). Coerentemente, in tutti gli altri percorsi del core la
convenzione è: **righe = `le`, colonne = `le_inv`**. In particolare nel motore
esatto `DimensionalityReductionProcessPermutationGroup` (stesso file):

```cpp
current_rows[0] = le;       // riga ~261
current_cols[0] = le_inv;   // riga ~262
```

La riga 595 rompeva questa convenzione usando `le` anche per le colonne.

## Procedura per applicare il fix
1. Modificare **solo** il sorgente canonico
   `cpp/PoseticDataAnalysis/POSets/dimensionality_reduction.cpp` (riga 595).
2. Sincronizzare le copie nel package R e Python:
   ```sh
   sh sync_core.sh
   ```
3. Ricostruire (su macOS serve l'SDK esplicito):
   ```sh
   export SDKROOT="$(xcrun --show-sdk-path)"; export MACOSX_DEPLOYMENT_TARGET=14.0
   # Python
   cd python && ARCHFLAGS="-arch arm64" python3 setup.py build_ext --inplace
   # R
   R CMD INSTALL R
   ```

## Verifica (eseguita)
- **Oracolo interno:** per ogni priorità `P`, la loss di
  `BidimentionalPosetRepresentation(P)` deve coincidere con la loss che
  `OptimalBidimensionalEmbedding` calcola per la stessa `P`.
  - Prima del fix: 12/12 mismatch (k=4).
  - Dopo il fix: **0/12** ✅
- **Oracolo CRAN 1.1.1:** confronto su tutte le 24 priorità (k=4), con
  `loss` + rappresentazione (`x`, `y`, `error`): **byte-identico** alla 1.1.1 ✅
