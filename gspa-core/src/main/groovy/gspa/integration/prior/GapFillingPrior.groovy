package gspa.integration.prior

import groovy.transform.PackageScope
import gspa.integration.IntegrationState
import gspa.integration.MetabolicGap
import gspa.integration.Prior
import gspa.model.AnnotationType
import org.slf4j.Logger
import org.slf4j.LoggerFactory

/**
 * Boosts candidate claims whose function matches a gapseq-identified
 * metabolic gap.
 *
 * <p>Plan §A.4 of Phase 7. For each gap {@code (pathway P, reaction R)}
 * with EC number {@code E} (and mapped GO term {@code F}), any candidate
 * claim whose functionId equals {@code E} or {@code F} earns
 * {@code +alphaGap}. Gapseq's own gap-fill guesses (marked
 * {@code gapseqGuessed = true}) get a reduced {@code +alphaGap * 0.7}.</p>
 *
 * <p>The metabolic gap list is a pre-computed input on
 * {@link IntegrationState#metabolicGaps}; the caller (pipeline) populates
 * it after running {@code GapseqPredictor}.</p>
 */
class GapFillingPrior implements Prior {

    private static final Logger log = LoggerFactory.getLogger(GapFillingPrior)

    private static final String EC_TYPE = AnnotationType.EC.name()
    private static final String GO_TYPE = AnnotationType.GO.name()

    /** Per-match boost magnitude (log-odds). Learned by the benchmark. */
    double alphaGap = 1.5d

    /** Discount for gapseq's own gap-fill guesses. */
    double gapseqGuessedFactor = 0.7d

    /** Optional reaction-local context support for gap candidate selection and scaling. */
    GapContextSupport contextSupport = null

    /**
     * Repair of the EC namespace mismatch (3.1.0-dev, off by default): integrated EC candidates are keyed
     * {@code protein|EC|EC:x.x.x.x} while gap records carry bare {@code x.x.x.x}, so with the default the
     * targeted rescue never reaches an EC candidate. When true, EC ids are compared without the {@code EC:} prefix
     * on both sides; GO ids are unchanged.
     */
    boolean ecNamespaceFix = false

    @PackageScope
    String matchId(String type, String functionId) {
        (ecNamespaceFix && type == EC_TYPE && functionId != null && functionId.startsWith('EC:'))
            ? functionId.substring(3)
            : functionId
    }

    private static final Set<String> GENERIC_CATALYTIC_ROOTS = [
        'GO:0003824', 'GO:0016491', 'GO:0016740', 'GO:0016787',
        'GO:0016829', 'GO:0016853', 'GO:0016874'
    ] as Set

    /** Cached per iteration: function_id → strongest boost magnitude (fallback when claimCounts is empty). */
    private Map<String, Double> boostByFunctionId = new LinkedHashMap<>()

    /** Cached per iteration: functionKey -> targeted log-odds adjustment when claimCounts is populated. */
    private Map<String, Double> targetedKeyBoosts = Collections.emptyMap()

    @Override
    String name() { 'gap_filling' }

    @Override
    Set<String> inputs() { ['metabolicGaps'] as Set }

    @Override
    void beginIteration(IntegrationState state) {
        boostByFunctionId = new LinkedHashMap<>()
        targetedKeyBoosts = Collections.emptyMap()
        if (contextSupport != null) contextSupport.resetReport()
        if (state.metabolicGaps == null || state.metabolicGaps.isEmpty()) return

        Set<String> allGapGoTerms = new LinkedHashSet<>()
        Map<String, List<Map.Entry<String, Double>>> candsByFunc = null
        if (state.claimCounts != null && !state.claimCounts.isEmpty()) {
            candsByFunc = [:].withDefault { [] }
            for (String fkey : state.posteriorLogOdds.keySet()) {
                String[] parts = IntegrationState.splitFunctionKey(fkey)
                if (parts == null) continue
                if (parts[1] != EC_TYPE && parts[1] != GO_TYPE) continue
                double likeProb = state.getLikelihoodProbability(fkey)
                if (likeProb >= 0.18d && likeProb <= IntegrationState.MAP_THRESHOLD) {
                    candsByFunc[matchId(parts[1], parts[2])] << new AbstractMap.SimpleImmutableEntry<>(fkey, likeProb)
                }
            }
        }

        Map<String, Double> topBoosts = new LinkedHashMap<>()
        for (MetabolicGap gap : state.metabolicGaps) {
            double mag = gap.gapseqGuessed ? (alphaGap * gapseqGuessedFactor) : alphaGap
            Set<String> gapGoTerms = new LinkedHashSet<>()
            Set<String> gapMatchFuncs = new LinkedHashSet<>()
            if (gap.ecNumber) {
                for (String rawEc : gap.ecNumber.split('[/,;\\s]+')) {
                    String ec = matchId(EC_TYPE, rawEc.trim())
                    if (!ec) continue
                    updateMax(ec, mag)
                    gapMatchFuncs << ec
                    String mappedGo = state.pathwayDatabase?.ec2go?.get(ec)
                    if (mappedGo) gapGoTerms << mappedGo
                }
            }
            if (gap.goTerm) {
                for (String rawGo : gap.goTerm.split('[,;\\s]+')) {
                    String go = rawGo.trim()
                    if (go) gapGoTerms << go
                }
            }
            for (String go : gapGoTerms) {
                updateMax(go, mag)
                gapMatchFuncs << go
                allGapGoTerms << go
                if (state.goOntology != null && !GENERIC_CATALYTIC_ROOTS.contains(go)) {
                    for (String desc : state.goOntology.getDescendants(go)) {
                        updateMax(desc, mag)
                        gapMatchFuncs << desc
                        allGapGoTerms << desc
                    }
                }
            }
            if (candsByFunc != null && !gapMatchFuncs.isEmpty()) {
                List<Map.Entry<String, Double>> cands = []
                for (String fid : gapMatchFuncs) {
                    List<Map.Entry<String, Double>> list = candsByFunc.get(fid)
                    if (list != null) cands.addAll(list)
                }
                if (!cands.isEmpty()) {
                    if (contextSupport == null) {
                        state.sortCandidatesForRescue(cands)
                        String fk = cands[0].key
                        double pVal = cands[0].value as double
                        if (state.candidateRescueTier(fk, pVal) >= 1) {
                            double bVal = Math.max(1.15d * mag, 0.14d - state.getLikelihoodLogOdds(fk))
                            topBoosts[fk] = Math.max(topBoosts.getOrDefault(fk, 0.0d), bVal)
                            if (ecNamespaceFix) boostGoImage(fk, mag, 1.0d, topBoosts, state)
                        }
                    } else {
                        Set<String> candidateProteinIds = new LinkedHashSet<>()
                        for (Map.Entry<String, Double> entry : cands) {
                            String[] parts = IntegrationState.splitFunctionKey(entry.key)
                            if (parts != null) candidateProteinIds << parts[0]
                        }
                        Map<String, Double> c = contextSupport.contextSupport(gap, candidateProteinIds, state)
                        if (c.isEmpty()) {
                            state.sortCandidatesForRescue(cands)
                            String fk = cands[0].key
                            double pVal = cands[0].value as double
                            if (state.candidateRescueTier(fk, pVal) >= 1) {
                                double bVal = Math.max(1.15d * mag, 0.14d - state.getLikelihoodLogOdds(fk))
                                topBoosts[fk] = Math.max(topBoosts.getOrDefault(fk, 0.0d), bVal)
                                if (ecNamespaceFix) boostGoImage(fk, mag, 1.0d, topBoosts, state)
                            }
                        } else {
                            cands.sort { a, b ->
                                int ta = state.candidateRescueTier(a.key, a.value as double)
                                int tb = state.candidateRescueTier(b.key, b.value as double)
                                int cmp = Integer.compare(tb, ta)
                                if (cmp != 0) return cmp
                                String pa = IntegrationState.splitFunctionKey(a.key)[0]
                                String pb = IntegrationState.splitFunctionKey(b.key)[0]
                                cmp = Double.compare(c.getOrDefault(pb, 0.0d) as double, c.getOrDefault(pa, 0.0d) as double)
                                if (cmp != 0) return cmp
                                cmp = Double.compare(b.value as double, a.value as double)
                                cmp != 0 ? cmp : (a.key <=> b.key)
                            }
                            String fk = cands[0].key
                            double pVal = cands[0].value as double
                            if (state.candidateRescueTier(fk, pVal) >= 1) {
                                String protein = IntegrationState.splitFunctionKey(fk)[0]
                                double contextFactor = 0.5d + (c.getOrDefault(protein, 0.0d) as double)
                                double bVal = Math.max(1.15d * mag, 0.14d - state.getLikelihoodLogOdds(fk)) *
                                    contextFactor
                                topBoosts[fk] = Math.max(topBoosts.getOrDefault(fk, 0.0d), bVal)
                                if (ecNamespaceFix) boostGoImage(fk, mag, contextFactor, topBoosts, state)
                            }
                        }
                    }
                }
            }
        }
        if (state.claimCounts != null && !state.claimCounts.isEmpty()) {
            Map<String, Double> boosts = state.computeProteinSpecificityPrior(null, allGapGoTerms, 0.38d * alphaGap, 0.35d * alphaGap)
            for (Map.Entry<String, Double> te : topBoosts.entrySet()) {
                boosts[te.key] = Math.max(boosts.getOrDefault(te.key, 0.0d), te.value)
            }
            targetedKeyBoosts = boosts
        }
        log.debug("GapFillingPrior: ${boostByFunctionId.size()} functions associated with metabolic gaps")
    }

    @Override
    double logOddsBoost(String proteinId, String functionKey, IntegrationState state) {
        if (state.claimCounts != null && !state.claimCounts.isEmpty()) {
            return targetedKeyBoosts.getOrDefault(functionKey, 0.0d)
        }
        if (boostByFunctionId.isEmpty()) return 0.0d
        String[] parts = IntegrationState.splitFunctionKey(functionKey)
        if (parts == null) return 0.0d
        String type = parts[1]
        String funcId = parts[2]
        if (type != EC_TYPE && type != GO_TYPE) return 0.0d
        return boostByFunctionId.getOrDefault(matchId(type, funcId), 0.0d)
    }

    private void boostGoImage(String fk, double mag, double contextFactor, Map<String, Double> topBoosts, IntegrationState state) {
        String[] parts = IntegrationState.splitFunctionKey(fk)
        if (parts == null || parts[1] != EC_TYPE) return
        String rawEc = parts[2]
        if (!rawEc) return
        String bareEc = rawEc.startsWith('EC:') ? rawEc.substring(3) : rawEc
        if (!bareEc) return
        List<String> goTerms
        if (state.ecToGoAlternatives != null) {
            goTerms = state.ecToGoAlternatives.get(bareEc)
        } else {
            String singleGo = state.pathwayDatabase?.ec2go?.get(bareEc)
            goTerms = singleGo != null ? Collections.singletonList(singleGo) : null
        }
        if (goTerms == null || goTerms.isEmpty()) return
        String protein = parts[0]
        for (String g : goTerms) {
            if (!g) continue
            String gk = IntegrationState.functionKey(protein, GO_TYPE, g)
            if (!state.posteriorLogOdds.containsKey(gk)) continue
            double bG = Math.max(1.15d * mag, 0.14d - state.getLikelihoodLogOdds(gk)) * contextFactor
            topBoosts[gk] = Math.max(topBoosts.getOrDefault(gk, 0.0d), bG)
        }
    }

    private void updateMax(String key, double value) {
        boostByFunctionId.merge(key, value, { a, b -> Math.max(a as double, b as double) })
    }
}
