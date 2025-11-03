process NN_NOTE_WARN {
  label 'note_warn'
  label 'default'

  input:
  path(pairwise_distance)   // pairwise_distance.txt
  path(assay2sample)        // assay2sample.txt
  path(assay2info)          // assay2info.txt
  path(meta_data)           // meta_data.txt
  path(genome_aliases)      // optional

  output:
  path("results/meta_data/QC_nearestneighbor_results.txt")

  script:
  """
  set -o pipefail

  echo "[DEBUG][NN_NOTE_WARN] PWD: \$(pwd)"
  echo "[DEBUG] Staged inputs:"
  ls -l

  # Basic sanity checks
  for f in "${pairwise_distance}" "${assay2sample}" "${assay2info}" "${meta_data}"; do
    if [[ ! -e "\$f" ]]; then echo "[ERROR] Missing input: \$f"; exit 1; fi
    if [[ ! -s "\$f" ]]; then echo "[ERROR] Empty input:   \$f"; exit 1; fi
  done

  mkdir -p results/nearest_neighbor results/meta_data

  echo "[DEBUG] Copying inputs into results/ tree"
  cp -v "${pairwise_distance}" results/nearest_neighbor/pairwise_distance.txt
  cp -v "${assay2sample}"      results/meta_data/
  cp -v "${assay2info}"        results/meta_data/
  cp -v "${meta_data}"         results/meta_data/
  if [[ -s "${genome_aliases}" ]]; then cp -v "${genome_aliases}" results/meta_data/ || true; fi

  echo "[DEBUG] Tree BEFORE generate_NN_note_warn.pl"
  find results -maxdepth 3 -type f -printf "%p\\t%k KB\\n" | sort

  echo "[DEBUG] Running: generate_NN_note_warn.pl ./results"
  generate_NN_note_warn.pl ./results

  echo "[DEBUG] Tree AFTER generate_NN_note_warn.pl"
  find results -maxdepth 3 -type f -printf "%p\\t%k KB\\n" | sort

  EXPECTED="results/meta_data/QC_nearestneighbor_results.txt"
  if [[ ! -s "\$EXPECTED" ]]; then
    echo "[WARN] Expected file not found or empty: \$EXPECTED"
    echo "[DEBUG] Trying to locate similarly-named outputs..."
    CAND=\$(find results/meta_data -maxdepth 1 -type f \\
             \\( -iname "*nearest*neighbor*result*.txt" -o -iname "QC_*nearest*neighbor*.txt" \\) \\
             | head -n 1 || true)
    if [[ -n "\$CAND" ]]; then
      echo "[WARN] Found candidate '\$CAND' — copying to expected name"
      cp -v "\$CAND" "\$EXPECTED"
    fi
  fi

  if [[ ! -s "\$EXPECTED" ]]; then
    echo "[ERROR] Failed to produce non-empty \$EXPECTED"
    echo "---- pairwise_distance.txt (head) ----"
    head -n 20 results/nearest_neighbor/pairwise_distance.txt || true
    echo "---- results/meta_data listing ----"
    ls -lh results/meta_data || true
    exit 2
  fi

  BYTES=\$(wc -c < "\$EXPECTED" | tr -d ' ')
  echo "[DEBUG] Success — wrote \${BYTES} bytes to \$EXPECTED"
  """
}

