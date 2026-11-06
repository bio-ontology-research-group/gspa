package gspa.integration

/**
 * Combines a set of {@link EvidenceClaim}s for the same (protein, function)
 * into a likelihood log-odds via Noisy-OR with correlation-group collapse.
 *
 * <p>Algorithm (plan §A.3):</p>
 * <ol>
 *   <li>Group claims by {@code evidenceType.correlationGroup()}.</li>
 *   <li>Within each group, take the single strongest claim —
 *       {@code argmax(reliability[type] * calibratedProb)}. This addresses
 *       non-independence between homology-family tools like DIAMOND and
 *       eggNOG that draw from overlapping databases.</li>
 *   <li>Compute Noisy-OR across groups:
 *       {@code p = 1 − ∏ (1 − w_t * p_g)}.</li>
 *   <li>Convert to log-odds, clip to [lMin, lMax].</li>
 * </ol>
 *
 * <p>Per-{@link EvidenceType} reliability weights are either learned by the
 * Phase 7.4 benchmark or set to the defaults in {@link #defaultReliability()}.</p>
 */
class EvidenceCombiner {

    /** Lower clip on log-odds to keep the combiner numerically stable. */
    double lMin = -12.0

    /** Upper clip on log-odds. */
    double lMax = 12.0

    /**
     * Optional bonus (log-odds) added when two claims within the same
     * correlation group come from genuinely distinct database sources
     * (metadata-tracked). Phase 7.4 learns this. Default 0 — disabled.
     */
    double secondOpinionBonus = 0.0

    /**
     * Enable within-protein EC conflict-ranking alignment (Stage 0/1 repair; default true since 3.1.0-dev;
     * false restores the previous behaviour).
     * When enabled, competing EC candidates on a protein with multi-predictor deep-learning
     * evidence have their Stage-0 likelihoods aligned to the unified deep-learning conflict-ranking
     * score {@link #computeConflictRankingScore(List)} without crossing the 0.5 call threshold.
     */
    boolean conflictRankingFix = true

    boolean isStage1ConflictRankingFix() { conflictRankingFix }
    boolean getStage1ConflictRankingFix() { conflictRankingFix }
    void setStage1ConflictRankingFix(boolean v) { this.conflictRankingFix = v }

    /**
     * Reliability weight for {@link EvidenceType#STRUCTURE_DEEPLEARNING} inside the unified
     * deep-learning conflict-ranking group when {@link #conflictRankingFix} is enabled (default 0.60).
     */
    double conflictStructureWeight = 0.60d

    /**
     * Distinct-source second-opinion bonus inside the unified deep-learning conflict-ranking group
     * when {@link #conflictRankingFix} is enabled (default 0.05).
     */
    double conflictSecondOpinionBonus = 0.05d

    /** Per-evidence-type reliability weights in [0, 1]. */
    Map<EvidenceType, Double> reliability

    EvidenceCombiner() {
        this.reliability = defaultReliability()
    }

    EvidenceCombiner(Map<EvidenceType, Double> reliability) {
        if (reliability != null && reliability.keySet().any { !(it instanceof EvidenceType) }) {
            this.reliability = defaultReliability()
            reliability.each { k, v ->
                if (k instanceof EvidenceType) {
                    this.reliability[k] = (v as Number).doubleValue()
                } else {
                    this.setProperty(String.valueOf(k), v)
                }
            }
        } else {
            this.reliability = reliability ?: defaultReliability()
        }
    }

    /**
     * Default reliability weights. Used when the benchmark has not yet
     * written learned values. Chosen so sequence homology and orthology
     * receive modest weight (they're the most commonly invoked sources),
     * structure-based evidence receives slightly higher weight (it's more
     * independent), and context signals are conservative.
     */
    static Map<EvidenceType, Double> defaultReliability() {
        Map<EvidenceType, Double> r = new EnumMap<>(EvidenceType)
        EvidenceType.values().each { r[it] = 0.6d }
        r[EvidenceType.SEQUENCE_SIMILARITY]      = 0.70d
        r[EvidenceType.SEQUENCE_DOMAIN]          = 0.75d
        r[EvidenceType.STRUCTURE_SIMILARITY]     = 0.80d
        r[EvidenceType.STRUCTURE_DEEPLEARNING]   = 0.75d
        r[EvidenceType.ORTHOLOGY]                = 0.70d
        r[EvidenceType.SEQUENCE_DEEPLEARNING]    = 0.65d
        r[EvidenceType.PROTEIN_LM_EMBEDDING]     = 0.65d
        r[EvidenceType.GENOMIC_CONTEXT]          = 0.45d
        r[EvidenceType.METABOLIC_CONTEXT]        = 0.55d
        r[EvidenceType.GENOMIC_LANGUAGE_MODEL]   = 0.55d
        r[EvidenceType.LOCALIZATION]             = 0.50d
        r[EvidenceType.DOMAIN_SPECIFIC_AMR]      = 0.85d
        r[EvidenceType.DOMAIN_SPECIFIC_CAZY]     = 0.80d
        r[EvidenceType.DOMAIN_SPECIFIC_BGC]      = 0.75d
        r[EvidenceType.DOMAIN_SPECIFIC_VF]       = 0.75d
        r[EvidenceType.SEQUENCE_MOTIF]           = 0.50d
        r
    }

    /**
     * Combine a list of claims about the same (protein, function) into a
     * posterior log-odds. Claims must share the same
     * {@link EvidenceClaim#functionKey()} — no check is made, the caller is
     * responsible.
     *
     * @return log-odds in [{@link #lMin}, {@link #lMax}]
     */
    double combineLikelihood(List<EvidenceClaim> claimsForSameFunction) {
        if (claimsForSameFunction == null || claimsForSameFunction.isEmpty()) {
            return lMin
        }

        // Step 1 + 2: group by correlation group, pick the strongest in each group.
        Map<String, List<EvidenceClaim>> byGroup = [:]
        for (EvidenceClaim c : claimsForSameFunction) {
            if (!c.hasFunctionalScore()) continue
            String g = c.evidenceType.correlationGroup()
            byGroup.computeIfAbsent(g, { k -> new ArrayList<EvidenceClaim>() }) << c
        }

        if (byGroup.isEmpty()) return lMin

        double oneMinusProd = 1.0d
        for (Map.Entry<String, List<EvidenceClaim>> entry : byGroup.entrySet()) {
            EvidenceClaim best = null
            double bestScore = -1.0d
            EvidenceClaim secondBest = null
            double secondBestScore = -1.0d
            for (EvidenceClaim c : entry.value) {
                double w = reliability.getOrDefault(c.evidenceType, 0.5d)
                double s = w * c.calibratedProb
                if (s > bestScore) {
                    secondBest = best
                    secondBestScore = bestScore
                    best = c
                    bestScore = s
                } else if (s > secondBestScore) {
                    secondBest = c
                    secondBestScore = s
                }
            }

            double p = bestScore
            // Second-opinion bonus: only if the two claims are from distinct databases.
            if (secondOpinionBonus > 0.0 && secondBest != null
                    && distinctDatabases(best, secondBest)) {
                p += secondOpinionBonus * secondBestScore
            }
            p = Math.min(0.999d, Math.max(0.001d, p))
            oneMinusProd *= (1.0d - p)
        }

        // Step 3: Noisy-OR combination across groups.
        double pPost = 1.0d - oneMinusProd
        pPost = Math.min(0.999999d, Math.max(1.0e-6d, pPost))

        // Step 4: convert to log-odds + clip.
        double logOdds = Math.log(pPost / (1.0d - pPost))
        Math.min(lMax, Math.max(lMin, logOdds))
    }

    /**
     * Heuristic: two within-group claims count as "distinct databases"
     * if they name different source predictors AND their metadata records
     * different target databases (or metadata is absent). The benchmark
     * can refine this later.
     */
    private static boolean distinctDatabases(EvidenceClaim a, EvidenceClaim b) {
        if (a.source && b.source && a.source != b.source) {
            Object dbA = a.metadata?.get('database')
            Object dbB = b.metadata?.get('database')
            if (dbA == null || dbB == null) return true
            return dbA != dbB
        }
        return false
    }

    /**
     * True when {@code type} is a deep-learning or protein language-model evidence type
     * that participates in the unified deep-learning conflict-ranking group.
     */
    static boolean isDeepLearningEvidenceType(EvidenceType type) {
        type == EvidenceType.SEQUENCE_DEEPLEARNING ||
            type == EvidenceType.PROTEIN_LM_EMBEDDING ||
            type == EvidenceType.STRUCTURE_DEEPLEARNING
    }

    /**
     * Compute the unified conflict-ranking probability score {@code S_rank(p, f)} for a
     * candidate's claims. Places {@link EvidenceType#SEQUENCE_DEEPLEARNING},
     * {@link EvidenceType#PROTEIN_LM_EMBEDDING}, and {@link EvidenceType#STRUCTURE_DEEPLEARNING}
     * into one unified group with reliability weight {@link #conflictStructureWeight} on
     * {@code STRUCTURE_DEEPLEARNING} and distinct-source second-opinion bonus
     * {@link #conflictSecondOpinionBonus}. Non-DL groups combine as in {@link #combineLikelihood}.
     */
    double computeConflictRankingScore(List<EvidenceClaim> claimsForSameFunction) {
        if (claimsForSameFunction == null || claimsForSameFunction.isEmpty()) {
            return 1.0e-6d
        }
        List<EvidenceClaim> dlClaims = new ArrayList<>()
        Map<String, List<EvidenceClaim>> otherGroups = new LinkedHashMap<>()
        for (EvidenceClaim c : claimsForSameFunction) {
            if (!c.hasFunctionalScore()) continue
            if (isDeepLearningEvidenceType(c.evidenceType)) {
                dlClaims.add(c)
            } else {
                String g = c.evidenceType.correlationGroup()
                otherGroups.computeIfAbsent(g, { k -> new ArrayList<EvidenceClaim>() }).add(c)
            }
        }
        if (dlClaims.isEmpty() && otherGroups.isEmpty()) {
            return 1.0e-6d
        }

        double oneMinusProd = 1.0d
        if (!dlClaims.isEmpty()) {
            EvidenceClaim best = null
            double bestScore = -1.0d
            for (EvidenceClaim c : dlClaims) {
                double w = c.evidenceType == EvidenceType.STRUCTURE_DEEPLEARNING ?
                    conflictStructureWeight : reliability.getOrDefault(c.evidenceType, 0.65d)
                double s = w * c.calibratedProb
                if (s > bestScore) {
                    bestScore = s
                    best = c
                }
            }
            double secondBestScore = -1.0d
            for (EvidenceClaim c : dlClaims) {
                if (c.is(best) || !distinctDatabases(best, c)) continue
                double w = c.evidenceType == EvidenceType.STRUCTURE_DEEPLEARNING ?
                    conflictStructureWeight : reliability.getOrDefault(c.evidenceType, 0.65d)
                double s = w * c.calibratedProb
                if (s > secondBestScore) {
                    secondBestScore = s
                }
            }
            double p = bestScore
            if (conflictSecondOpinionBonus > 0.0d && secondBestScore > 0.0d) {
                p += conflictSecondOpinionBonus * secondBestScore
            }
            p = Math.min(0.999d, Math.max(0.001d, p))
            oneMinusProd *= (1.0d - p)
        }

        for (Map.Entry<String, List<EvidenceClaim>> entry : otherGroups.entrySet()) {
            EvidenceClaim best = null
            double bestScore = -1.0d
            EvidenceClaim secondBest = null
            double secondBestScore = -1.0d
            for (EvidenceClaim c : entry.value) {
                double w = reliability.getOrDefault(c.evidenceType, 0.5d)
                double s = w * c.calibratedProb
                if (s > bestScore) {
                    secondBest = best
                    secondBestScore = bestScore
                    best = c
                    bestScore = s
                } else if (s > secondBestScore) {
                    secondBest = c
                    secondBestScore = s
                }
            }
            double p = bestScore
            if (secondOpinionBonus > 0.0d && secondBest != null && distinctDatabases(best, secondBest)) {
                p += secondOpinionBonus * secondBestScore
            }
            p = Math.min(0.999d, Math.max(0.001d, p))
            oneMinusProd *= (1.0d - p)
        }

        double pPost = 1.0d - oneMinusProd
        Math.min(0.999999d, Math.max(1.0e-6d, pPost))
    }

    /**
     * Align Stage-0 likelihoods of competing {@link gspa.model.AnnotationType#EC} candidates
     * on the same protein to their within-protein {@link #computeConflictRankingScore(List)}
     * ordering, separately within the called tier ({@code L_0 >= 0}, {@code p_0 >= 0.5}) and
     * uncalled tier ({@code L_0 < 0}, {@code p_0 < 0.5}) so no candidate ever crosses the
     * {@code 0.5} call threshold. Only proteins with at least two competing EC candidates and
     * multi-predictor or multi-type deep-learning evidence are eligible; single-predictor runs
     * are untouched.
     *
     * @return summary counts {@code [adjustedProteins: int, adjustedKeys: int]}
     */
    Map<String, Integer> alignProteinConflictLikelihoods(
            Map<String, List<EvidenceClaim>> byKey,
            Map<String, Double> likelihood) {
        if (!conflictRankingFix || byKey == null || likelihood == null || byKey.isEmpty()) {
            return [adjustedProteins: 0, adjustedKeys: 0]
        }

        Map<String, List<String>> ecKeysByProtein = new LinkedHashMap<>()
        for (Map.Entry<String, List<EvidenceClaim>> entry : byKey.entrySet()) {
            List<EvidenceClaim> claims = entry.value
            if (claims == null || claims.isEmpty()) continue
            EvidenceClaim first = claims.first()
            if (first.functionType != gspa.model.AnnotationType.EC) continue
            ecKeysByProtein.computeIfAbsent(first.proteinId, { k -> new ArrayList<String>() }).add(entry.key)
        }

        int adjustedProteins = 0
        int adjustedKeys = 0

        for (Map.Entry<String, List<String>> pEntry : ecKeysByProtein.entrySet()) {
            List<String> keys = pEntry.value
            if (keys.size() < 2) continue

            Set<String> sources = new LinkedHashSet<>()
            Set<EvidenceType> dlTypes = EnumSet.noneOf(EvidenceType)
            for (String k : keys) {
                for (EvidenceClaim c : byKey.get(k)) {
                    if (!c.hasFunctionalScore()) continue
                    if (c.source) sources.add(c.source)
                    if (isDeepLearningEvidenceType(c.evidenceType)) {
                        dlTypes.add(c.evidenceType)
                    }
                }
            }
            if (dlTypes.isEmpty() || (sources.size() < 2 && dlTypes.size() < 2)) {
                continue
            }

            List<String> called = new ArrayList<>()
            List<String> uncalled = new ArrayList<>()
            for (String k : keys) {
                double l0 = likelihood.getOrDefault(k, lMin)
                if (l0 >= 0.0d) called.add(k)
                else uncalled.add(k)
            }

            boolean proteinChanged = false
            for (int t = 0; t < 2; t++) {
                List<String> tier = (t == 0) ? called : uncalled
                if (tier.size() < 2) continue
                double pFloor = (t == 0) ? 0.5d : 1.0e-4d

                Map<String, Double> sRankMap = new LinkedHashMap<>()
                Map<String, Double> rawMaxMap = new LinkedHashMap<>()
                Map<String, Double> pOrigMap = new LinkedHashMap<>()
                Map<String, String> cleanEcMap = new LinkedHashMap<>()

                for (String k : tier) {
                    List<EvidenceClaim> cList = byKey.get(k)
                    sRankMap.put(k, computeConflictRankingScore(cList))
                    double rMax = 0.0d
                    for (EvidenceClaim c : cList) {
                        if (c.hasFunctionalScore() && c.rawScore > rMax) {
                            rMax = c.rawScore
                        }
                    }
                    rawMaxMap.put(k, rMax)
                    double l0 = likelihood.getOrDefault(k, lMin)
                    pOrigMap.put(k, sigmoid(l0))
                    cleanEcMap.put(k, normalizeEc(cList.first().functionId))
                }

                List<String> ranked = new ArrayList<>(tier)
                ranked.sort { String a, String b ->
                    int cmp = Double.compare(sRankMap.get(b), sRankMap.get(a))
                    if (cmp != 0) return cmp
                    cmp = Double.compare(rawMaxMap.get(b), rawMaxMap.get(a))
                    if (cmp != 0) return cmp
                    cmp = Double.compare(pOrigMap.get(b), pOrigMap.get(a))
                    if (cmp != 0) return cmp
                    return cleanEcMap.get(a) <=> cleanEcMap.get(b)
                }

                int m = ranked.size()
                double pTop = pOrigMap.get(ranked.get(0))
                double minHeadroom = m * 1.0e-5d
                if (pTop < pFloor + minHeadroom) {
                    pTop = Math.min(0.999999d, pFloor + minHeadroom)
                }
                double step = Math.min(1.0e-4d, (pTop - pFloor) / (double) (m + 1))

                double prevP = pTop
                String topKey = ranked.get(0)
                if (Math.abs(pTop - pOrigMap.get(topKey)) > 1.0e-12d) {
                    likelihood.put(topKey, toClippedLogOdds(pTop))
                    adjustedKeys++
                    proteinChanged = true
                }
                for (int i = 1; i < m; i++) {
                    String k = ranked.get(i)
                    double orig = pOrigMap.get(k)
                    double val = orig >= prevP ? Math.min(orig, Math.max(pFloor, prevP - step)) : orig
                    if (Math.abs(val - orig) > 1.0e-12d) {
                        likelihood.put(k, toClippedLogOdds(val))
                        adjustedKeys++
                        proteinChanged = true
                    }
                    prevP = val
                }
            }
            if (proteinChanged) {
                adjustedProteins++
            }
        }
        [adjustedProteins: adjustedProteins, adjustedKeys: adjustedKeys]
    }

    private double toClippedLogOdds(double p) {
        double pClamped = Math.min(0.999999d, Math.max(1.0e-6d, p))
        double lo = Math.log(pClamped / (1.0d - pClamped))
        Math.min(lMax, Math.max(lMin, lo))
    }

    private static double sigmoid(double x) {
        if (x >= 500.0d) return 1.0d
        if (x <= -500.0d) return 0.0d
        1.0d / (1.0d + Math.exp(-x))
    }

    private static String normalizeEc(String fid) {
        String s = (fid ?: '').trim()
        while (s.regionMatches(true, 0, 'EC:', 0, 3) || s.regionMatches(true, 0, 'EC ', 0, 3)) {
            s = s.substring(3).trim()
        }
        s
    }
}
