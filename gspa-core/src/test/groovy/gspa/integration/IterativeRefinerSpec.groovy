package gspa.integration

import gspa.model.AnnotationType
import gspa.model.Contig
import gspa.model.Genome
import gspa.model.Protein
import spock.lang.Specification

class IterativeRefinerSpec extends Specification {

    private static ClaimProvenance independentTarget(int candidates, double probability, double boost) {
        def reliability = new EnumMap<EvidenceType, Double>(EvidenceType)
        EvidenceType.values().each { reliability[it] = 1.0d }
        def refiner = new IterativeRefiner(new EvidenceCombiner(reliability))
        refiner.priorEngine.register([
            name: { 'fixed-target-context' },
            beginIteration: { IntegrationState ignored -> },
            inputs: { Collections.emptySet() },
            logOddsBoost: { String protein, String key, IntegrationState ignored -> protein == 'target' ? boost : 0.0d }
        ] as Prior)
        def claims = [claim('target', 'GO:0006412', 'diamond', EvidenceType.SEQUENCE_SIMILARITY, probability)]
        for (int i = 1; i < candidates; i++) {
            claims << claim("unrelated_$i".toString(), 'GO:0003735', 'diamond', EvidenceType.SEQUENCE_SIMILARITY, 0.8d)
        }
        refiner.refine(claims, new IntegrationState(new Genome(id: 'independent')))
            .provenance['target|GO|GO:0006412']
    }

    def "adding unrelated candidates across the old 100-candidate boundary cannot change a score"() {
        when:
        def results = [1, 99, 100, 101, 1000].collect { independentTarget(it, 0.2d, 4.0d) }

        then:
        results.every { Math.abs(it.finalProbability - results[0].finalProbability) < 1e-12d }
        results.every { it.convergenceIter == results[0].convergenceIter }
        // Preserve the conservative weak-evidence rule used in existing whole-genome runs.
        results.every { it.finalLogOdds <= 0.12d }
        results.every { it.finalProbability > 0.2d }
        // Recorded for the 100/101/1000-candidate cases before the repair.
        Math.abs(results[-1].finalProbability - 0.5240973543916296d) < 1e-12d
    }

    def "count-independent weak-evidence cap preserves strong positive and negative context behavior"() {
        when:
        def single = independentTarget(1, probability, boost)
        def large = independentTarget(100, probability, boost)

        then:
        Math.abs(single.finalProbability - large.finalProbability) < 1e-12d
        (boost > 0) ? single.finalProbability > probability : single.finalProbability < probability
        probability > 0.5d && boost > 0 ? single.finalLogOdds > 0.12d : true

        where:
        probability | boost
        0.8d        | 4.0d
        0.2d        | -4.0d
        0.8d        | -4.0d
    }

    private static EvidenceClaim claim(String protein, String funcId, String source,
                                       EvidenceType type, double prob, String aspect = 'BP') {
        new EvidenceClaim(
            proteinId: protein,
            functionType: AnnotationType.GO,
            functionId: funcId,
            goAspect: aspect,
            evidenceType: type,
            source: source,
            rawScore: prob,
            calibratedProb: prob,
        )
    }

    def "single-pass refine emits one annotation per (protein, function)"() {
        given:
        def reliability = new EnumMap<EvidenceType, Double>(EvidenceType)
        EvidenceType.values().each { reliability[it] = 1.0 }
        def refiner = new IterativeRefiner(new EvidenceCombiner(reliability))
        def state = new IntegrationState(new Genome(id: 'test'))
        def claims = [
            claim('p1', 'GO:0006412', 'diamond',  EvidenceType.SEQUENCE_SIMILARITY, 0.8),
            claim('p1', 'GO:0006412', 'foldseek', EvidenceType.STRUCTURE_SIMILARITY, 0.6),
            claim('p1', 'GO:0003735', 'pfam',     EvidenceType.SEQUENCE_DOMAIN, 0.7),
            claim('p2', 'GO:0006412', 'diamond',  EvidenceType.SEQUENCE_SIMILARITY, 0.5),
        ]

        when:
        def result = refiner.refine(claims, state)

        then:
        result.annotations.size() == 3
        result.provenance.size() == 3
        result.provenance['p1|GO|GO:0006412'].supportingClaims.size() == 2
        result.provenance['p1|GO|GO:0003735'].supportingClaims.size() == 1
        result.provenance['p2|GO|GO:0006412'].supportingClaims.size() == 1
    }

    def "posterior probability for independent sources reflects Noisy-OR"() {
        given:
        def reliability = new EnumMap<EvidenceType, Double>(EvidenceType)
        EvidenceType.values().each { reliability[it] = 1.0 }
        def refiner = new IterativeRefiner(new EvidenceCombiner(reliability))
        def state = new IntegrationState(new Genome(id: 'test'))
        def claims = [
            claim('p1', 'GO:0006412', 'diamond',  EvidenceType.SEQUENCE_SIMILARITY, 0.8),
            claim('p1', 'GO:0006412', 'foldseek', EvidenceType.STRUCTURE_SIMILARITY, 0.6),
        ]

        when:
        def result = refiner.refine(claims, state)

        then:
        def prov = result.provenance['p1|GO|GO:0006412']
        // Expected Noisy-OR: p = 1 - 0.2*0.4 = 0.92
        Math.abs(prov.finalProbability - 0.92d) < 1e-6
    }

    def "correlated sources in same group do not double-count"() {
        given:
        def reliability = new EnumMap<EvidenceType, Double>(EvidenceType)
        EvidenceType.values().each { reliability[it] = 1.0 }
        def refiner = new IterativeRefiner(new EvidenceCombiner(reliability))
        def state = new IntegrationState(new Genome(id: 'test'))
        def claims = [
            claim('p1', 'GO:0006412', 'diamond',       EvidenceType.SEQUENCE_SIMILARITY, 0.8),
            claim('p1', 'GO:0006412', 'eggnog-mapper', EvidenceType.ORTHOLOGY, 0.7),
            claim('p1', 'GO:0006412', 'pfam',          EvidenceType.SEQUENCE_DOMAIN, 0.6),
        ]

        when:
        def result = refiner.refine(claims, state)

        then:
        // All three collapse to the 'homology' group; single-claim log-odds of 0.8.
        def prov = result.provenance['p1|GO|GO:0006412']
        Math.abs(prov.finalProbability - 0.8d) < 1e-6
    }

    def "state receives all posterior log-odds after refinement"() {
        given:
        def refiner = new IterativeRefiner(new EvidenceCombiner())
        def state = new IntegrationState(new Genome(id: 'test'))
        def claims = [
            claim('p1', 'GO:0001', 'diamond', EvidenceType.SEQUENCE_SIMILARITY, 0.7),
            claim('p2', 'GO:0002', 'pfam',    EvidenceType.SEQUENCE_DOMAIN, 0.8),
        ]

        when:
        refiner.refine(claims, state)

        then:
        state.size() == 2
        state.get('p1|GO|GO:0001') != 0.0
        state.get('p2|GO|GO:0002') != 0.0
        state.get('nonexistent') == 0.0
    }

    def "pinned floor protects a DM-promoted claim from downward clipping"() {
        given:
        def reliability = new EnumMap<EvidenceType, Double>(EvidenceType)
        EvidenceType.values().each { reliability[it] = 1.0 }
        def refiner = new IterativeRefiner(new EvidenceCombiner(reliability))
        def state = new IntegrationState(new Genome(id: 'test'))
        // Pin p1|GO|GO:0009999 at log-odds 3.0 (~prob 0.953)
        def pinned = new ClaimKey(proteinId: 'p1', functionType: AnnotationType.GO, functionId: 'GO:0009999')
        state.setPinnedFloor(pinned, 3.0d)
        // Only weak evidence for the pinned claim (calibratedProb 0.1 → log-odds ~ -2.2);
        // without the floor the final posterior probability would be ~0.1.
        def claims = [
            claim('p1', 'GO:0009999', 'dark_matter', EvidenceType.DARK_MATTER, 0.1),
            claim('p1', 'GO:0001', 'diamond', EvidenceType.SEQUENCE_SIMILARITY, 0.8),
        ]

        when:
        def result = refiner.refine(claims, state)

        then:
        def prov = result.provenance['p1|GO|GO:0009999']
        prov.finalLogOdds >= 3.0d - 1e-9
        prov.finalProbability > 0.95d
        // Unpinned claim clips normally.
        def other = result.provenance['p1|GO|GO:0001']
        other.finalProbability < 0.9d
    }

    def "refined annotations carry the integrated source tag"() {
        given:
        def refiner = new IterativeRefiner(new EvidenceCombiner())
        def state = new IntegrationState(new Genome(id: 'test'))
        def claims = [
            claim('p1', 'GO:0006412', 'diamond', EvidenceType.SEQUENCE_SIMILARITY, 0.8),
        ]

        when:
        def result = refiner.refine(claims, state)

        then:
        def ann = result.annotations.annotations.first()
        ann.source == 'integrated'
        ann.value == 'GO:0006412'
        ann.goAspect == 'BP'
    }

    // --- Reference copy of the pre-optimization dynamic-Groovy algorithm ---

    private static double referenceClip(EvidenceCombiner combiner, double logOdds, String functionKey, IntegrationState state) {
        double clamped = Math.min(combiner.lMax, Math.max(combiner.lMin, logOdds))
        if (state != null && state.pinnedFloors != null) {
            Double floor = state.pinnedFloors[functionKey]
            if (floor != null && floor > clamped) return Math.min(combiner.lMax, floor)
        }
        clamped
    }

    private static double referenceMeanAbsDelta(Map<String, Double> a, Map<String, Double> b) {
        if (a.isEmpty() && b.isEmpty()) return 0.0d
        Set<String> keys = new LinkedHashSet<>()
        keys.addAll(a.keySet())
        keys.addAll(b.keySet())
        double sum = 0.0d
        int changedCount = 0
        for (String k : keys) {
            double pA = referenceSigmoid(a.getOrDefault(k, 0.0d))
            double pB = referenceSigmoid(b.getOrDefault(k, 0.0d))
            double diff = Math.abs(pA - pB)
            if (diff > 1e-9d) {
                sum += diff
                changedCount++
            }
        }
        changedCount == 0 ? 0.0d : (sum / changedCount)
    }

    private static double referenceSigmoid(double x) {
        if (x >= 500.0) return 1.0d
        if (x <= -500.0) return 0.0d
        1.0d / (1.0d + Math.exp(-x))
    }

    private static IntegratedAnnotationSet referenceRefine(
            EvidenceCombiner combiner,
            PriorEngine priorEngine,
            int maxIter,
            double epsilon,
            double damping,
            List<EvidenceClaim> claims,
            IntegrationState state) {
        Map<String, List<EvidenceClaim>> byKey = ClaimExtractor.groupByFunctionKey(claims.findAll { it.hasFunctionalScore() })

        Map<String, Double> likelihood = new LinkedHashMap<>()
        Map<String, Integer> counts = new LinkedHashMap<>()
        for (Map.Entry<String, List<EvidenceClaim>> entry : byKey.entrySet()) {
            likelihood[entry.key] = combiner.combineLikelihood(entry.value)
            counts[entry.key] = entry.value.collect { [it.source, it.evidenceType] }.toSet().size()
        }

        Map<String, Double> posteriorLogOdds = new LinkedHashMap<>(likelihood)
        state.likelihoodLogOdds = new LinkedHashMap<>(likelihood)
        state.claimCounts = counts
        state.updatePosteriors(posteriorLogOdds)

        int iterationsRun = 0
        double prevDelta = Double.POSITIVE_INFINITY
        int consecutiveIncreases = 0
        Map<String, Double> lastStableSnapshot = new LinkedHashMap<>(posteriorLogOdds)

        int maxIterations = priorEngine.isEmpty() ? 1 : maxIter

        for (int iter = 0; iter < maxIterations; iter++) {
            if (state.specificityAdjustedKeys != null) state.specificityAdjustedKeys.clear()
            priorEngine.beginIteration(state)

            Map<String, Double> newLogOdds = new LinkedHashMap<>()
            for (Map.Entry<String, List<EvidenceClaim>> entry : byKey.entrySet()) {
                String key = entry.key
                double lLik = likelihood[key]
                double lPri = priorEngine.totalBoost(entry.value.first().proteinId, key, state)
                if (lPri > 0.0d && lLik < 0.0d) {
                    lPri = Math.min(lPri, 0.12d - lLik)
                }
                double lNew = referenceClip(combiner, lLik + lPri, key, state)

                double lOld = posteriorLogOdds.getOrDefault(key, lLik)
                double lDamped = (1.0d - damping) * lOld + damping * lNew
                Double floor = state.pinnedFloors != null ? state.pinnedFloors[key] : null
                if (floor != null && lDamped < floor) {
                    lDamped = Math.min(combiner.lMax, (double) floor)
                }
                newLogOdds[key] = lDamped
            }

            double delta = referenceMeanAbsDelta(newLogOdds, posteriorLogOdds)

            posteriorLogOdds = newLogOdds
            state.updatePosteriors(posteriorLogOdds)
            iterationsRun = iter + 1

            if (delta < epsilon) {
                break
            }

            if (delta > prevDelta) {
                consecutiveIncreases++
                if (consecutiveIncreases >= 2) {
                    posteriorLogOdds = lastStableSnapshot
                    state.updatePosteriors(posteriorLogOdds)
                    break
                }
            } else {
                consecutiveIncreases = 0
                lastStableSnapshot = new LinkedHashMap<>(posteriorLogOdds)
            }
            prevDelta = delta
        }

        IntegratedAnnotationSet out = new IntegratedAnnotationSet()
        for (Map.Entry<String, List<EvidenceClaim>> entry : byKey.entrySet()) {
            String key = entry.key
            List<EvidenceClaim> group = entry.value
            double lLik = likelihood[key]
            double lFinal = posteriorLogOdds[key]
            double pFinal = referenceSigmoid(lFinal)

            Map<String, Double> priorContribs =
                priorEngine.isEmpty()
                    ? Collections.<String, Double>emptyMap()
                    : priorEngine.perPriorBoost(group.first().proteinId, key, state)

            ClaimProvenance prov = new ClaimProvenance(
                functionKey: key,
                proteinId: group.first().proteinId,
                supportingClaims: new ArrayList<EvidenceClaim>(group),
                priorContributions: priorContribs,
                likelihoodLogOdds: lLik,
                finalLogOdds: lFinal,
                finalProbability: pFinal,
                convergenceIter: iterationsRun,
            )

            gspa.model.Annotation ann = new gspa.model.Annotation(
                type: group.first().functionType,
                value: group.first().functionId,
                score: pFinal,
                source: 'integrated',
                evidence: 'IEA',
                goAspect: group.first().goAspect,
                evidenceType: group.first().evidenceType,
            )
            out.put(prov, ann)
        }
        out
    }

    static class RefPrior1 implements Prior {
        @Override String name() { 'p_boost_1' }
        @Override Set<String> inputs() { Collections.emptySet() }
        @Override double logOddsBoost(String pid, String key, IntegrationState s) {
            pid in ['p1', 'p3', 'p5'] ? 0.65d : 0.15d
        }
    }

    static class RefPrior2 implements Prior {
        @Override String name() { 'p_penal_2' }
        @Override Set<String> inputs() { Collections.emptySet() }
        @Override double logOddsBoost(String pid, String key, IntegrationState s) {
            key.endsWith('GO:0002') ? -0.85d : 0.0d
        }
    }

    static class RefPrior3 implements Prior {
        double cachedMean = 0.0d
        @Override String name() { 'p_state_3' }
        @Override Set<String> inputs() { Collections.emptySet() }
        @Override void beginIteration(IntegrationState s) {
            double total = 0.0d
            for (Double v : s.posteriorLogOdds.values()) total += v
            cachedMean = s.posteriorLogOdds.isEmpty() ? 0.0d : (total / s.posteriorLogOdds.size())
        }
        @Override double logOddsBoost(String pid, String key, IntegrationState s) {
            0.25d * cachedMean
        }
    }

    static class RefPrior4 implements Prior {
        @Override String name() { 'p_boost_4' }
        @Override Set<String> inputs() { Collections.emptySet() }
        @Override double logOddsBoost(String pid, String key, IntegrationState s) {
            s.get(key) > 0.0d ? 0.45d : -0.20d
        }
    }

    static class RefPrior5 implements Prior {
        @Override String name() { 'p_penal_5' }
        @Override Set<String> inputs() { Collections.emptySet() }
        @Override double logOddsBoost(String pid, String key, IntegrationState s) {
            pid == 'p4' ? -1.10d : 0.05d
        }
    }

    static class RefPrior6 implements Prior {
        @Override String name() { 'p_mixed_6' }
        @Override Set<String> inputs() { Collections.emptySet() }
        @Override double logOddsBoost(String pid, String key, IntegrationState s) {
            (key.hashCode() & 1) == 0 ? 0.30d : -0.35d
        }
    }

    static class RefPrior7 implements Prior {
        int iter = 0
        @Override String name() { 'p_iter_7' }
        @Override Set<String> inputs() { Collections.emptySet() }
        @Override void beginIteration(IntegrationState s) { iter++ }
        @Override double logOddsBoost(String pid, String key, IntegrationState s) {
            0.10d * iter
        }
    }

    private static void registerSevenPriors(PriorEngine engine) {
        engine.register(new RefPrior1(), 1.0d)
        engine.register(new RefPrior2(), 1.25d)
        engine.register(new RefPrior3(), 0.8d)
        engine.register(new RefPrior4(), 0.9d)
        engine.register(new RefPrior5(), 1.1d)
        engine.register(new RefPrior6(), 0.7d)
        engine.register(new RefPrior7(), 0.5d)
    }

    def "multi-iteration refine with 7 priors and pinned floor is bit-identical to reference old algorithm"() {
        given:
        def reliability = new EnumMap<EvidenceType, Double>(EvidenceType)
        EvidenceType.values().each { reliability[it] = 1.0d }

        def combinerActual = new EvidenceCombiner(reliability)
        def refiner = new IterativeRefiner(combinerActual)
        refiner.maxIter = 6
        refiner.epsilon = 1e-6d
        refiner.damping = 0.5d
        registerSevenPriors(refiner.priorEngine)

        def combinerRef = new EvidenceCombiner(reliability)
        def refPriorEngine = new PriorEngine()
        registerSevenPriors(refPriorEngine)

        def claims = [
            claim('p1', 'GO:0001', 'diamond',  EvidenceType.SEQUENCE_SIMILARITY, 0.75d),
            claim('p1', 'GO:0001', 'foldseek', EvidenceType.STRUCTURE_SIMILARITY, 0.55d),
            claim('p1', 'GO:0002', 'pfam',     EvidenceType.SEQUENCE_DOMAIN, 0.65d),
            claim('p2', 'GO:0001', 'diamond',  EvidenceType.SEQUENCE_SIMILARITY, 0.35d),
            claim('p2', 'GO:0002', 'diamond',  EvidenceType.SEQUENCE_SIMILARITY, 0.82d),
            claim('p3', 'GO:0003', 'eggnog',   EvidenceType.ORTHOLOGY, 0.42d),
            claim('p3', 'GO:0003', 'diamond',  EvidenceType.SEQUENCE_SIMILARITY, 0.40d),
            claim('p4', 'GO:0004', 'dark_matter', EvidenceType.DARK_MATTER, 0.15d),
            claim('p5', 'GO:0005', 'pfam',     EvidenceType.SEQUENCE_DOMAIN, 0.90d),
        ]

        def pinnedKey = new ClaimKey(proteinId: 'p4', functionType: AnnotationType.GO, functionId: 'GO:0004')
        def stateActual = new IntegrationState(new Genome(id: 'test'))
        stateActual.setPinnedFloor(pinnedKey, 2.75d)

        def stateRef = new IntegrationState(new Genome(id: 'test'))
        stateRef.setPinnedFloor(pinnedKey, 2.75d)

        when:
        def actual = refiner.refine(claims, stateActual)
        def expected = referenceRefine(combinerRef, refPriorEngine, 6, 1e-6d, 0.5d, claims, stateRef)

        then:
        stateActual.posteriorLogOdds.keySet().toList() == stateRef.posteriorLogOdds.keySet().toList()
        for (String k : stateRef.posteriorLogOdds.keySet()) {
            assert stateActual.posteriorLogOdds[k] == stateRef.posteriorLogOdds[k]
        }
        actual.provenance.keySet().toList() == expected.provenance.keySet().toList()
        for (String k : expected.provenance.keySet()) {
            ClaimProvenance pa = actual.provenance[k]
            ClaimProvenance pe = expected.provenance[k]
            assert pa.convergenceIter == pe.convergenceIter
            assert pa.convergenceIter > 1
            assert pa.likelihoodLogOdds == pe.likelihoodLogOdds
            assert pa.finalLogOdds == pe.finalLogOdds
            assert pa.finalProbability == pe.finalProbability
            assert pa.priorContributions.keySet().toList() == pe.priorContributions.keySet().toList()
            for (String pk : pe.priorContributions.keySet()) {
                assert pa.priorContributions[pk] == pe.priorContributions[pk]
            }
        }
        actual.provenance['p4|GO|GO:0004'].finalLogOdds >= 2.75d
    }

    def "meanAbsDelta matches reference LinkedHashSet union on identical, overlapping, and disjoint key sets"() {
        expect:
        IterativeRefiner.meanAbsDelta(a, b) == referenceMeanAbsDelta(a, b)

        where:
        a | b
        [:] as LinkedHashMap<String, Double> | [:] as LinkedHashMap<String, Double>
        [k1: 0.5d, k2: -1.2d, k3: 2.3d] as LinkedHashMap<String, Double> | [k1: 0.5d, k2: -1.2d, k3: 2.3d] as LinkedHashMap<String, Double>
        [k1: 0.5d, k2: -1.2d, k3: 2.3d, k4: 0.1d] as LinkedHashMap<String, Double> | [k2: -0.4d, k3: 1.9d, k5: -2.0d, k6: 0.8d] as LinkedHashMap<String, Double>
        [a1: -3.0d, a2: 0.0d, a3: 4.5d] as LinkedHashMap<String, Double> | [b1: 1.1d, b2: -0.7d, b3: 2.2d] as LinkedHashMap<String, Double>
        [k1: 0.0d, k2: 1.0d] as LinkedHashMap<String, Double> | [k2: 1.0d + 1e-12d, k3: 0.0d, k4: -0.5d] as LinkedHashMap<String, Double>
    }
}
