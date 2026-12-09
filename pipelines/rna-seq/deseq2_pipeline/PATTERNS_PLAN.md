# Generalizzazione dei pattern → firme scelte a runtime

## Stato degli step
- [x] Step 0: branch `pipeline/deseq2_patterns` e piano
- [x] Step 1: helper comune `signature_helpers.R` (nessun cambio di comportamento)
- [x] Step 2: pattern da config in v2 (`pattern`, `pattern_sets.csv`, summary, genes files)
- [ ] Step 3: grafici sui pattern
- [ ] Step 4: pulizia
- [ ] Dopo: GO su `pipeline/deseq2_pathways`

## Context
I pattern erano costanti biologiche (KO/EE/WT, 3 gruppi), calcolate da `classify_pattern()` e ripetute a mano in `enrichment_helpers.R`, `three_groups_reactome.R` e `three_groups_supp_tables.R`.
`deseq2_analysis_v2.R` scrive ora una colonna generica `signature` (una relazione `>`/`<`/`=` per ogni coppia di gruppi) al posto di `pattern`. Il CSV non ha più `pattern`, quindi alcuni punti sono rotti:
- `summary.txt` e i file `genes_*.txt` di v2 escono vuoti;
- l'analisi GO lavora su insiemi di geni vuoti e cerca colonne `padj_*` con i nomi vecchi.

Le firme possibili sono 3^(n·(n−1)/2): 27 con 3 gruppi, 729 con 4. Non si possono elencare a mano: vanno scelte in base ai dati.

**Obiettivo:**
- le combinazioni (firme) si costruiscono sempre a runtime, per qualsiasi numero di gruppi;
- **modalità manuale**: nel config elenchi i "pattern" che ti interessano, ognuno con un nome e definito come una o più combinazioni, e si analizzano solo quelli;
- **modalità automatica**: se il config non definisce pattern, si prendono le firme più numerose (comportamento attuale dei grafici);
- la scelta si fa una volta sola per tessuto, in v2, e finisce in `pattern_sets.csv`; i grafici leggono quel file (il GO lo userà in un passo successivo).

## Design

### 1. config.yml: pattern definiti come combinazioni
```yaml
patterns:
  min_genes: 5      # sotto questa soglia un pattern non viene analizzato
  max_n: 8          # solo modalita' automatica
  # Vuoto -> modalita' automatica (top firme per numero di geni).
  # Se presente -> si usano SOLO questi, nell'ordine dato (= priorita').
  sets:
    - label: "KO altered, rescued by EE"
      match:   # una o piu' combinazioni; i confronti non citati = qualsiasi stato
        - {Bex3KO_vs_WT_Control: ">", Bex3KO_EE_vs_WT_Control: "=", Bex3KO_EE_vs_Bex3KO: "<"}
        - {Bex3KO_vs_WT_Control: "<", Bex3KO_EE_vs_WT_Control: "=", Bex3KO_EE_vs_Bex3KO: ">"}
    - label: "KO altered, EE intermediate"
      match:
        - {Bex3KO_vs_WT_Control: ">", Bex3KO_EE_vs_WT_Control: "=", Bex3KO_EE_vs_Bex3KO: "="}
        - {Bex3KO_vs_WT_Control: "<", Bex3KO_EE_vs_WT_Control: "=", Bex3KO_EE_vs_Bex3KO: "="}
```
- Le chiavi sono i nomi dei confronti, come nelle colonne `log2FC_<confronto>`. Così non conta l'ordine e non serve conoscere gli id interni.
- Più combinazioni sotto `match` vengono unite (OR). Così si ricostruiscono i vecchi pattern, che univano su e giù, ma anche pattern con una direzione sola.
- Un confronto omesso vale come `*` (qualsiasi stato).
- Un nome di confronto inesistente fa fermare lo script con un errore che elenca i confronti validi.

### 2. Nuovo `scripts/r/signature_helpers.R` (fonte unica)
- Spostare `pair_state()` e `pattern_signature()` da [deseq2_analysis_v2.R:37-46](../scripts/r/deseq2_analysis_v2.R#L37-L46). Rinominare `pattern_signature` in `build_signature`.
- Spostare `pretty_signature()` da [deseq2_charts.R:35](../scripts/r/deseq2_charts.R#L35).
- `pair_states_from_tab(tab, padj_cut)`: una tabella geni × confronti con `>`/`<`/`=`, ricavata dalle colonne `padj_*`/`log2FC_*` del CSV. È la base sia della firma sia del match.
  - Funziona anche sul CSV già prodotto, quindi i pattern si provano in console R senza rilanciare DESeq2.
- `signature_id(s)`: una lettera per confronto, nell'ordine delle colonne del CSV: `>`→U (numeratore più alto), `<`→D (più basso), `=`→N (non significativo). Esempio: `sig_UND` = Bex3KO > WT, Bex3KO_EE = WT, Bex3KO_EE < Bex3KO. Lo stesso id vale in Hc e in Cb.
  - Si usa **solo** nei nomi dei file in modalità automatica. In modalità manuale il nome del file viene dalla label (`pattern_file()` riusato da `enrichment_helpers.R`).
  - Titoli dei grafici, summary ed Excel mostrano sempre la firma per esteso (`pretty_signature`, una riga per confronto).
  - `pattern_sets.csv` ha sempre id e firma estesa affiancati.
- `pattern_membership(states, sets, lrt_ok)`: matrice logica geni × pattern, TRUE se il gene combacia con almeno una combinazione del pattern.
  - **Un gene può stare in più pattern** (es. "KO altered" con `*` e "KO altered, rescued by EE"): nessuna priorità, nessun errore.
  - Conta solo per i geni LRT-significativi.
- `pattern_column(membership, lrt_ok)`:
  - label unite con `"; "` (es. `"KO altered; KO altered, rescued by EE"`);
  - `"Other"` se il gene è LRT-significativo ma non combacia con nessun pattern;
  - `"Not significant (LRT)"` se l'LRT non è significativo.
  - Le label non possono contenere `;`: si controlla all'avvio, insieme ai nomi dei confronti.
- `genes_in_pattern(tab, label)`: `tab$gene_id` dei geni che hanno `label` fra quelle della colonna `pattern` (split su `"; "`). È l'unico punto che legge la colonna a valle; nessuno fa `tab$pattern == p`.
- `auto_patterns(tab, max_n, min_genes)`: la logica di `top_signatures()` ([deseq2_charts.R:27](../scripts/r/deseq2_charts.R#L27)). Ogni firma scelta diventa un set con label = `pretty_signature` e id = `signature_id`.
- `pattern_table(...)` produce `pattern_sets.csv`:
  - colonne `id, label, definition, n_genes, selected`;
  - `id` è uno slug della label in modalità manuale, `sig_XXX` in automatica;
  - `selected = n_genes >= min_genes`.

### 3. Colonna `pattern` di nuovo nel CSV
`three_groups_results.csv` avrà:
- `signature`: sempre presente, la combinazione grezza;
- `pattern`: la label o le label assegnate, separate da `"; "`.

A valle si legge `pattern` solo tramite `genes_in_pattern()`. In modalità automatica le firme sono esclusive per costruzione, quindi la colonna ha sempre un solo valore.

## Esecuzione a step

**Branch**: `pipeline/deseq2_patterns`, creato da `pipeline/deseq2`, che è stabile e contiene già v2, charts e SnakeFile.
**Obiettivo di questo piano: vedere i pattern**, cioè `pattern_sets.csv`, le colonne `signature`/`pattern` nel CSV e i grafici per pattern. Il GO resta fuori.

Il piano viene salvato nel repo come `pipelines/rna-seq/deseq2_pipeline/PATTERNS_PLAN.md`, con una checklist degli step.
**Un commit per step. Dopo ogni step mi fermo e verifichi tu prima di passare al successivo.**

### Step 0: branch e piano
- `git switch -c pipeline/deseq2_patterns pipeline/deseq2`.
- Scrivere `PATTERNS_PLAN.md`, cioè questo piano, e fare il commit (`docs(deseq2_patterns): add generalization plan`).

### Step 1: helper comune, senza cambiare il comportamento
- Creare `scripts/r/signature_helpers.R` con `pair_state`, `build_signature` (l'attuale `pattern_signature`), `pretty_signature` e `signature_id`.
- `deseq2_analysis_v2.R` e `deseq2_charts.R` lo usano con `source` e perdono le loro copie.
- Verifica: rieseguendo, `three_groups_results.csv` e i grafici sono identici a prima.

### Step 2: pattern da config in v2
- Aggiungere la sezione `patterns:` in config.yml, all'inizio senza `sets`, quindi in modalità automatica.
- Aggiungere all'helper:
  - la validazione del config (nomi dei confronti, `;` nelle label);
  - `pattern_membership`, `pattern_column`, `auto_patterns`, `pattern_table`, `genes_in_pattern`.
- v2:
  - colonna `pattern`;
  - `pattern_sets.csv`;
  - `summary.txt` corretto;
  - file `genes_<id>.txt`;
  - niente più `source` di `classify_three_patterns.R`.
- SnakeFile: aggiungere a `deseq2_analysis` l'output `pattern_sets.csv` e il param `patterns`.
- **Prova rapida (prima del rerun)**: in console R, `source("…/signature_helpers.R")`, leggere il `three_groups_results.csv` esistente, poi `pair_states_from_tab()` → `pattern_membership()` con i `sets` scritti a mano, e guardare `colSums()`.
- Verifica:
  - modalità automatica: conteggi diversi da zero;
  - poi `sets` con i vecchi pattern: conteggi uguali a `classify_pattern()`;
  - poi un pattern largo: un gene in due pattern.

### Step 3: grafici sui pattern
- `deseq2_charts.R` legge `pattern_sets.csv` e costruisce `sig_genes` in formato lungo (gene, pattern).
- Togliere `top_signatures()`.
- SnakeFile: aggiungere l'input `pattern_sets.csv` a `deseq2_charts`.
- Verifica: in modalità automatica grafici uguali a prima; con `sets` un pannello per label.

### Step 4: pulizia
- `workbook_properties.R`: descrizioni delle colonne.
- Commenti "legacy" sulle costanti di `enrichment_helpers.R`.
- Reactome/GSEA/supp_tables/Venn: da migrare dopo, con lo stesso schema.

## Dettaglio per file (riferimento per gli step)

### 4. `deseq2_analysis_v2.R`
- Fare il `source` di `signature_helpers.R` al posto di `classify_three_patterns.R`, e togliere il blocco `#tab$pattern` commentato.
- Calcolare `tab$signature`, come oggi, e `tab$pattern` con `pattern_membership()` + `pattern_column()` se `sets` è nel config, altrimenti con `auto_patterns()`.
- Scrivere `three_groups_<tissue>/pattern_sets.csv`.
- `summary.txt`:
  - numero di geni per pattern (`colSums(membership)`): la somma può superare il totale e lo dice esplicitamente;
  - numero di geni in più di un pattern;
  - numero di geni "Other";
  - conteggio per `signature`, utile per capire quali combinazioni esistono davvero e scrivere il config.
- Scrivere `genes_<id>.txt` / `genes_<id>_symbols.txt` solo per i set `selected`.
- Nuovo param Snakemake: `patterns = config.get("patterns", {})`.

### 5. `deseq2_charts.R`
- Togliere `top_signatures()` e `pretty_signature()`; fare il `source` dell'helper.
- Leggere `pattern_sets.csv[selected]` da `dirname(input_file)`.
- Costruire `sig_genes` in formato lungo, una riga per coppia (gene, pattern) usando `genes_in_pattern()`. Un gene in due pattern compare in entrambi i pannelli.
- Gli attuali drawer (heatmap con `facet_grid`, profili con `facet_wrap`, boxplot dei top geni) lavorano già per gruppo. Cambia solo la colonna di raggruppamento (`pattern` lungo invece di `signature`) e la chiave delle righe della heatmap, che diventa gene + pattern.
- Togliere i default `max_signatures`/`min_genes` dalla firma della funzione.

### 6. SnakeFile
- `deseq2_analysis`: aggiungere l'output `pattern_sets.csv` per tessuto e il param `patterns`.
- `deseq2_charts`: aggiungere l'input `pattern_sets.csv`.

### 7. Ritocchi minori
- `workbook_properties.R`: aggiornare la descrizione delle colonne `pattern` (label da config o firma automatica) e `signature`.
- `enrichment_helpers.R`: le costanti (`deseq_dir`, `tissues`, `contrasts`, `patterns`, `pattern_file`) restano finché i vecchi script gsea, reactome e supp_tables le usano. Vanno marcate come legacy con un commento.
- `classify_three_patterns.R`: diventa inutile, perché i suoi pattern si scrivono nel config come `sets`. Resta finché i vecchi script non sono migrati.

### Fuori scope (passo successivo)
- **GO** (`three_groups_go_kegg.R` → regola `deseq2_pathway_analysis` su `pipeline/deseq2_pathways`): uno per confronto, uno per pattern via `genes_in_pattern()` e `pattern_sets.csv`, dopo aver portato lì questo branch.
Reactome, GSEA, supp_tables e Venn: si migrano con lo stesso schema, leggendo `pattern_sets.csv` invece della costante `patterns`.

## Verifica
1. `snakemake -s pipelines/rna-seq/deseq2_pipeline/SnakeFile -n` (dry run): DAG senza conflitti di output.
2. Senza `sets` nel config (modalità automatica): `pattern_sets.csv` con id `sig_XXX`, grafici identici a oggi, `summary.txt` con conteggi diversi da zero.
3. Con `sets` (i vecchi pattern riscritti nel config, tutti esclusivi): i conteggi per pattern devono coincidere con quelli di `classify_pattern()` sugli stessi dati. È un confronto una tantum, a mano sul CSV.
4. Aggiungere un pattern largo (es. "KO altered", un solo confronto specificato): i geni "rescued" devono comparire in tutti e due, nella colonna `pattern` (`"A; B"`) e nei due pannelli dei grafici.
5. Un nome di confronto sbagliato, o una label con `;`, nel config deve fermare lo script con un errore chiaro.
