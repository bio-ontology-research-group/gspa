package gspa.integration

import gspa.model.AnnotationType
import spock.lang.Specification

class EvidenceCombinerSpec extends Specification {

    private static EvidenceClaim claim(String source, EvidenceType type, double prob) {
        new EvidenceClaim(
            proteinId: 'p1',
            functionType: AnnotationType.GO,
            functionId: 'GO:0006412',
            evidenceType: type,
            source: source,
            rawScore: prob,
            calibratedProb: prob,
        )
    }

    private static double sigmoid(double x) { 1.0 / (1.0 + Math.exp(-x)) }

    def "empty claim list yields minimum log-odds"() {
        given:
        def combiner = new EvidenceCombiner()

        expect:
        combiner.combineLikelihood([]) == combiner.lMin
        combiner.combineLikelihood(null) == combiner.lMin
    }

    def "single claim with reliability=1.0 matches logit(p)"() {
        given:
        def reliability = new EnumMap<EvidenceType, Double>(EvidenceType)
        EvidenceType.values().each { reliability[it] = 1.0 }
        def combiner = new EvidenceCombiner(reliability)
        def c = claim('diamond', EvidenceType.SEQUENCE_SIMILARITY, 0.8)

        when:
        double logOdds = combiner.combineLikelihood([c])

        then:
        // w=1.0, p=0.8 → log(0.8/0.2) = log(4) ≈ 1.3863
        Math.abs(logOdds - Math.log(4.0)) < 1e-6
    }

    def "two claims in the same correlation group collapse to the strongest"() {
        given:
        def reliability = new EnumMap<EvidenceType, Double>(EvidenceType)
        EvidenceType.values().each { reliability[it] = 1.0 }
        def combiner = new EvidenceCombiner(reliability)

        // DIAMOND and eggNOG both live in 'homology' group — non-independent.
        def diamondClaim = claim('diamond', EvidenceType.SEQUENCE_SIMILARITY, 0.9)
        def eggnogClaim  = claim('eggnog-mapper', EvidenceType.ORTHOLOGY, 0.7)

        when:
        double logOdds = combiner.combineLikelihood([diamondClaim, eggnogClaim])

        then:
        // Should collapse to DIAMOND (0.9) and ignore eggNOG — log(9).
        Math.abs(logOdds - Math.log(9.0)) < 1e-6
    }

    def "two claims in different correlation groups combine via Noisy-OR"() {
        given:
        def reliability = new EnumMap<EvidenceType, Double>(EvidenceType)
        EvidenceType.values().each { reliability[it] = 1.0 }
        def combiner = new EvidenceCombiner(reliability)

        def homologyClaim  = claim('diamond', EvidenceType.SEQUENCE_SIMILARITY, 0.8)
        def structureClaim = claim('foldseek', EvidenceType.STRUCTURE_SIMILARITY, 0.6)

        when:
        double logOdds = combiner.combineLikelihood([homologyClaim, structureClaim])

        then:
        // Noisy-OR: p = 1 - (1-0.8)(1-0.6) = 1 - 0.08 = 0.92
        // log-odds = log(0.92/0.08) ≈ 2.4423
        double expected = Math.log(0.92d / 0.08d)
        Math.abs(logOdds - expected) < 1e-6
    }

    def "three independent groups combine multiplicatively"() {
        given:
        def reliability = new EnumMap<EvidenceType, Double>(EvidenceType)
        EvidenceType.values().each { reliability[it] = 1.0 }
        def combiner = new EvidenceCombiner(reliability)

        def homology = claim('diamond', EvidenceType.SEQUENCE_SIMILARITY, 0.7)
        def structure = claim('foldseek', EvidenceType.STRUCTURE_SIMILARITY, 0.6)
        def motif = claim('motif', EvidenceType.SEQUENCE_MOTIF, 0.5)

        when:
        double logOdds = combiner.combineLikelihood([homology, structure, motif])

        then:
        // p = 1 - 0.3*0.4*0.5 = 1 - 0.06 = 0.94
        double expected = Math.log(0.94d / 0.06d)
        Math.abs(logOdds - expected) < 1e-6
    }

    def "reliability weight attenuates each claim's contribution"() {
        given:
        def reliability = new EnumMap<EvidenceType, Double>(EvidenceType)
        EvidenceType.values().each { reliability[it] = 1.0 }
        reliability[EvidenceType.SEQUENCE_SIMILARITY] = 0.5
        def combiner = new EvidenceCombiner(reliability)
        def c = claim('diamond', EvidenceType.SEQUENCE_SIMILARITY, 0.8)

        when:
        double logOdds = combiner.combineLikelihood([c])

        then:
        // Effective p = 0.5 * 0.8 = 0.4 → log(0.4/0.6)
        Math.abs(logOdds - Math.log(0.4d / 0.6d)) < 1e-6
    }

    def "log-odds is clipped to [lMin, lMax]"() {
        given:
        def reliability = new EnumMap<EvidenceType, Double>(EvidenceType)
        EvidenceType.values().each { reliability[it] = 1.0 }
        def combiner = new EvidenceCombiner(reliability)

        // Many strong claims in different groups → very high pPost.
        def claims = [
            claim('diamond',  EvidenceType.SEQUENCE_SIMILARITY,    0.999),
            claim('foldseek', EvidenceType.STRUCTURE_SIMILARITY,   0.999),
            claim('motif',    EvidenceType.SEQUENCE_MOTIF,         0.999),
            claim('context',  EvidenceType.GENOMIC_CONTEXT,        0.999),
        ]

        when:
        double logOdds = combiner.combineLikelihood(claims)

        then:
        logOdds <= combiner.lMax
        logOdds > combiner.lMax - 1   // close to upper clip
    }

    def "correlation-group collapse chooses strongest by reliability * prob"() {
        given:
        def reliability = new EnumMap<EvidenceType, Double>(EvidenceType)
        EvidenceType.values().each { reliability[it] = 0.6 }
        reliability[EvidenceType.SEQUENCE_DOMAIN] = 0.9   // higher-weight type
        def combiner = new EvidenceCombiner(reliability)

        def diamondClaim = claim('diamond', EvidenceType.SEQUENCE_SIMILARITY, 0.8) // 0.6*0.8 = 0.48
        def pfamClaim    = claim('pfam', EvidenceType.SEQUENCE_DOMAIN, 0.6)       // 0.9*0.6 = 0.54

        when:
        double logOdds = combiner.combineLikelihood([diamondClaim, pfamClaim])

        then:
        // Should pick Pfam (0.54) over Diamond (0.48); single-claim log-odds of 0.54.
        Math.abs(logOdds - Math.log(0.54d / 0.46d)) < 1e-6
    }

    private static EvidenceClaim ecClaim(String proteinId, String ecId, String source, EvidenceType type, double rawScore) {
        double cal = 1.0d / (1.0d + Math.exp(-(4.0d * rawScore - 2.0d)))
        new EvidenceClaim(
            proteinId: proteinId,
            functionType: AnnotationType.EC,
            functionId: ecId,
            evidenceType: type,
            source: source,
            rawScore: rawScore,
            calibratedProb: cal,
        )
    }

    def "conflictRankingFix is on by default; conflictRankingFix false restores the previous unaligned IterativeRefiner output"() {
        given:
        List<EvidenceClaim> claims = [
            ecClaim('p1', 'EC:1.1.1.1', 'clean', EvidenceType.PROTEIN_LM_EMBEDDING, 0.96d),
            ecClaim('p1', 'EC:1.1.1.1', 'mapred', EvidenceType.SEQUENCE_DEEPLEARNING, 0.95d),
            ecClaim('p1', 'EC:1.1.1.1', 'deepectransformer', EvidenceType.SEQUENCE_DEEPLEARNING, 0.94d),
            ecClaim('p1', 'EC:2.2.2.2', 'topec', EvidenceType.STRUCTURE_DEEPLEARNING, 0.88d),
        ]
        def defaultCombiner = new EvidenceCombiner()
        def defaultRefiner = new IterativeRefiner(defaultCombiner)
        def defaultState = new IntegrationState()

        def onCombiner = new EvidenceCombiner(conflictRankingFix: true)
        def onRefiner = new IterativeRefiner(onCombiner)
        def onState = new IntegrationState()

        def offCombiner = new EvidenceCombiner(conflictRankingFix: false)
        def offRefiner = new IterativeRefiner(offCombiner)
        def offState = new IntegrationState()

        when:
        IntegratedAnnotationSet defaultOut = defaultRefiner.refine(claims, defaultState)
        IntegratedAnnotationSet onOut = onRefiner.refine(claims, onState)
        IntegratedAnnotationSet offOut = offRefiner.refine(claims, offState)
        File tmpBase = new File(System.getenv('TMPDIR') ?: '/home/leechuck/tmp')
        tmpBase.mkdirs()
        File defaultTsv = File.createTempFile('s1c-default-', '.tsv', tmpBase)
        File onTsv = File.createTempFile('s1c-on-', '.tsv', tmpBase)
        File offTsv = File.createTempFile('s1c-off-', '.tsv', tmpBase)
        defaultTsv.deleteOnExit()
        onTsv.deleteOnExit()
        offTsv.deleteOnExit()
        gspa.integration.workflow.IntegrationArtifacts.writeIntegratedOutputTsv(defaultOut, defaultTsv)
        gspa.integration.workflow.IntegrationArtifacts.writeIntegratedOutputTsv(onOut, onTsv)
        gspa.integration.workflow.IntegrationArtifacts.writeIntegratedOutputTsv(offOut, offTsv)

        then:
        defaultCombiner.conflictRankingFix
        defaultCombiner.stage1ConflictRankingFix
        defaultRefiner.stage1ConflictRankingFix
        defaultRefiner.lastConflictAdjustedProteins == 1
        defaultRefiner.lastConflictAdjustedKeys == 1
        defaultTsv.bytes == onTsv.bytes
        defaultOut.provenance['p1|EC|EC:1.1.1.1'].finalProbability > defaultOut.provenance['p1|EC|EC:2.2.2.2'].finalProbability
        !offCombiner.conflictRankingFix
        !offRefiner.stage1ConflictRankingFix
        offRefiner.lastConflictAdjustedProteins == 0
        offRefiner.lastConflictAdjustedKeys == 0
        defaultTsv.bytes != offTsv.bytes
        // Under off, single topec STRUCTURE_DEEPLEARNING (0.75 weight) beats 3 sequence predictors (0.65 weight).
        offOut.provenance['p1|EC|EC:2.2.2.2'].finalProbability > offOut.provenance['p1|EC|EC:1.1.1.1'].finalProbability
    }

    def "conflictRankingFix on fixes H4 structure-weight inversion and H2+H1 cross-group Noisy-OR inversion while preserving call tier"() {
        given: 'p1 exhibits H4 (single topec 0.88 vs 3 sequence predictors ~0.95); p2 exhibits H2+H1 (mapred 0.92 + noise graphec 0.05 vs 3 sequence predictors 0.99)'
        List<EvidenceClaim> claims = [
            // Protein p1: H4 pattern
            ecClaim('p1', 'EC:1.1.1.1', 'clean', EvidenceType.PROTEIN_LM_EMBEDDING, 0.96d),
            ecClaim('p1', 'EC:1.1.1.1', 'mapred', EvidenceType.SEQUENCE_DEEPLEARNING, 0.95d),
            ecClaim('p1', 'EC:1.1.1.1', 'deepectransformer', EvidenceType.SEQUENCE_DEEPLEARNING, 0.94d),
            ecClaim('p1', 'EC:2.2.2.2', 'topec', EvidenceType.STRUCTURE_DEEPLEARNING, 0.88d),
            // Protein p2: H2+H1 pattern
            ecClaim('p2', 'EC:3.1.1.1', 'clean', EvidenceType.PROTEIN_LM_EMBEDDING, 0.99d),
            ecClaim('p2', 'EC:3.1.1.1', 'deepectransformer', EvidenceType.SEQUENCE_DEEPLEARNING, 0.99d),
            ecClaim('p2', 'EC:3.1.1.1', 'deepprozyme', EvidenceType.SEQUENCE_DEEPLEARNING, 0.98d),
            ecClaim('p2', 'EC:3.2.2.2', 'mapred', EvidenceType.SEQUENCE_DEEPLEARNING, 0.92d),
            ecClaim('p2', 'EC:3.2.2.2', 'graphec', EvidenceType.STRUCTURE_DEEPLEARNING, 0.05d),
            // Protein p3: single-predictor control (clean only) — must remain untouched
            ecClaim('p3', 'EC:4.1.1.1', 'clean', EvidenceType.PROTEIN_LM_EMBEDDING, 0.90d),
            ecClaim('p3', 'EC:4.1.1.2', 'clean', EvidenceType.PROTEIN_LM_EMBEDDING, 0.75d),
        ]

        when:
        def offRefiner = new IterativeRefiner(new EvidenceCombiner(conflictRankingFix: false))
        def onRefiner = new IterativeRefiner(new EvidenceCombiner(conflictRankingFix: true))
        IntegratedAnnotationSet offOut = offRefiner.refine(claims, new IntegrationState())
        IntegratedAnnotationSet onOut = onRefiner.refine(claims, new IntegrationState())

        then: 'baseline (off) inverts both p1 and p2'
        offOut.provenance['p1|EC|EC:2.2.2.2'].finalProbability > offOut.provenance['p1|EC|EC:1.1.1.1'].finalProbability
        offOut.provenance['p2|EC|EC:3.2.2.2'].finalProbability > offOut.provenance['p2|EC|EC:3.1.1.1'].finalProbability

        and: 'with conflictRankingFix on, multi-predictor sequence consensus ranks #1 on both p1 and p2'
        onRefiner.lastConflictAdjustedProteins == 2
        onRefiner.lastConflictAdjustedKeys == 2
        onOut.provenance['p1|EC|EC:1.1.1.1'].finalProbability > onOut.provenance['p1|EC|EC:2.2.2.2'].finalProbability
        onOut.provenance['p2|EC|EC:3.1.1.1'].finalProbability > onOut.provenance['p2|EC|EC:3.2.2.2'].finalProbability

        and: 'top-ranked candidates are not artificially inflated and called rivals stay above the 0.5 call floor'
        onOut.provenance['p1|EC|EC:1.1.1.1'].finalProbability == offOut.provenance['p1|EC|EC:1.1.1.1'].finalProbability
        onOut.provenance['p2|EC|EC:3.1.1.1'].finalProbability == offOut.provenance['p2|EC|EC:3.1.1.1'].finalProbability
        onOut.provenance['p1|EC|EC:2.2.2.2'].finalProbability >= 0.5d
        onOut.provenance['p2|EC|EC:3.2.2.2'].finalProbability >= 0.5d

        and: 'single-predictor protein p3 is completely unchanged'
        onOut.provenance['p3|EC|EC:4.1.1.1'].finalLogOdds == offOut.provenance['p3|EC|EC:4.1.1.1'].finalLogOdds
        onOut.provenance['p3|EC|EC:4.1.1.2'].finalLogOdds == offOut.provenance['p3|EC|EC:4.1.1.2'].finalLogOdds
    }
}
