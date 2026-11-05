package gspa.integration.prior

import gspa.integration.IntegrationState
import gspa.integration.MetabolicGap
import gspa.model.Genome
import gspa.model.GenomeLayout
import gspa.model.ProteinLocus
import gspa.model.Strand
import gspa.ontology.ModuleDefinitions
import gspa.ontology.PathwayDatabase
import gspa.ontology.PathwayGraph
import spock.lang.Specification

class GenomicContextPriorEcSpec extends Specification {

    private static double logOdds(double p) {
        Math.log(p / (1.0d - p))
    }

    /**
     * Two KEGG modules in PathwayDatabase:
     *   KEGG:M00001 -> 1.1.1.1, 1.1.1.2, 1.1.1.3 (plus partial 1.1.1.- ignored)
     *   KEGG:M00002 -> 2.2.2.1, 2.2.2.2
     * Plus a non-module pathway KEGG:00010 -> 9.9.9.9 (ignored by EC branch).
     */
    private static PathwayDatabase buildModulePathwayDb() {
        def db = new PathwayDatabase()

        def m1 = new PathwayGraph(pathwayId: 'KEGG:M00001', pathwayName: 'Module 1')
        m1.addReaction('R1')
        m1.mapReactionToEC('R1', 'EC:1.1.1.1')
        m1.addReaction('R2')
        m1.mapReactionToEC('R2', '1.1.1.2')
        m1.addReaction('R3')
        m1.mapReactionToEC('R3', 'EC:1.1.1.3')
        m1.addReaction('Rpartial')
        m1.mapReactionToEC('Rpartial', 'EC:1.1.1.-')
        m1.metaClass.getRequiredGoTerms = { -> ['GO:0006412', 'GO:0003735'] as Set }
        db.pathways['KEGG:M00001'] = m1

        def m2 = new PathwayGraph(pathwayId: 'KEGG:M00002', pathwayName: 'Module 2')
        m2.addReaction('R4')
        m2.mapReactionToEC('R4', 'EC:2.2.2.1')
        m2.addReaction('R5')
        m2.mapReactionToEC('R5', 'EC:2.2.2.2')
        m2.metaClass.getRequiredGoTerms = { -> ['GO:0006096', 'GO:0004340'] as Set }
        db.pathways['KEGG:M00002'] = m2

        def mainMap = new PathwayGraph(pathwayId: 'KEGG:00010', pathwayName: 'Main Map')
        mainMap.addReaction('R9')
        mainMap.mapReactionToEC('R9', 'EC:9.9.9.9')
        db.pathways['KEGG:00010'] = mainMap

        db
    }

    /**
     * Two-contig layout with both strands and a 300-bp boundary case:
     *   chr1:
     *     g1: 100..900 (+)     midpoint 500
     *     g2: 1200..2000 (+)   gap from g1 = 300 (boundary -> co-operonic with g1)
     *     g3: 2301..3100 (+)   gap from g2 = 301 (> 300 break -> new operon)
     *     g4: 3200..4000 (-)   gap from g3 = 100, opposite strand (strand break -> new operon)
     *     g5: 4100..4900 (-)   gap from g4 = 100, same (-) strand (co-operonic with g4)
     *   chr2:
     *     h1: 1000..1800 (+)
     *     h2: 1750..2500 (+)   overlap (-50 <= 300, co-operonic with h1)
     *     h3: 20000..20800 (+) 20 kb away (new operon)
     *     h4: 20900..21700 (+) gap = 100 (co-operonic with h3)
     */
    private static GenomeLayout buildLayout() {
        def layout = new GenomeLayout('g')
        layout.add(new ProteinLocus(genomeId: 'g', proteinId: 'g1', contig: 'chr1', start: 100, end: 900, strand: Strand.PLUS))
        layout.add(new ProteinLocus(genomeId: 'g', proteinId: 'g2', contig: 'chr1', start: 1200, end: 2000, strand: Strand.PLUS))
        layout.add(new ProteinLocus(genomeId: 'g', proteinId: 'g3', contig: 'chr1', start: 2301, end: 3100, strand: Strand.PLUS))
        layout.add(new ProteinLocus(genomeId: 'g', proteinId: 'g4', contig: 'chr1', start: 3200, end: 4000, strand: Strand.MINUS))
        layout.add(new ProteinLocus(genomeId: 'g', proteinId: 'g5', contig: 'chr1', start: 4100, end: 4900, strand: Strand.MINUS))
        layout.add(new ProteinLocus(genomeId: 'g', proteinId: 'h1', contig: 'chr2', start: 1000, end: 1800, strand: Strand.PLUS))
        layout.add(new ProteinLocus(genomeId: 'g', proteinId: 'h2', contig: 'chr2', start: 1750, end: 2500, strand: Strand.PLUS))
        layout.add(new ProteinLocus(genomeId: 'g', proteinId: 'h3', contig: 'chr2', start: 20000, end: 20800, strand: Strand.PLUS))
        layout.add(new ProteinLocus(genomeId: 'g', proteinId: 'h4', contig: 'chr2', start: 20900, end: 21700, strand: Strand.PLUS))
        layout.finishLoading()
        layout
    }

    private static IntegrationState buildBaseState() {
        def state = new IntegrationState(new Genome(id: 'g'))
        state.pathwayDatabase = buildModulePathwayDb()
        state.genomeLayout = buildLayout()
        state
    }

    private static void putClaim(IntegrationState state, String fkey, double likeProb, Double postProb = null) {
        double lLo = logOdds(likeProb)
        double pLo = postProb != null ? logOdds(postProb) : lLo
        state.likelihoodLogOdds[fkey] = lLo
        state.posteriorLogOdds[fkey] = pLo
    }

    def "operon window: respects 300-bp boundary, >300-bp break, strand break, overlaps, and contig boundaries"() {
        given:
        def state = buildBaseState()
        // g1 is strong anchor for M00001 (1.1.1.1); g2 (300-bp gap) and g3 (301-bp gap) have candidate 1.1.1.2
        putClaim(state, 'g1|EC|EC:1.1.1.1', 0.85d)
        putClaim(state, 'g2|EC|EC:1.1.1.2', 0.35d)
        putClaim(state, 'g3|EC|EC:1.1.1.2', 0.35d)
        // g4 (-) has candidate 1.1.1.3; g3 (+) has strong 1.1.1.1 (strand break -> no boost from g3)
        putClaim(state, 'g3|EC|EC:1.1.1.1', 0.90d)
        putClaim(state, 'g4|EC|EC:1.1.1.3', 0.30d)
        // g5 (-) has strong M00002 (2.2.2.1); g4 (-) has candidate 2.2.2.2 (same MINUS operon -> boosted)
        putClaim(state, 'g5|EC|EC:2.2.2.1', 0.80d)
        putClaim(state, 'g4|EC|EC:2.2.2.2', 0.30d)
        // chr2: h1 and h2 overlap -> co-operonic
        putClaim(state, 'h1|EC|EC:1.1.1.1', 0.75d)
        putClaim(state, 'h2|EC|EC:1.1.1.2', 0.25d)

        def prior = new GenomicContextPrior(operonEcPrior: true, operonEcWindow: 'operon', operonEcOperonGapBp: 300, operonEcWeight: 1.2d)

        when:
        prior.beginIteration(state)

        then:
        prior.logOddsBoost('g2', 'g2|EC|EC:1.1.1.2', state) == 1.2d
        prior.logOddsBoost('g3', 'g3|EC|EC:1.1.1.2', state) == 0.0d
        prior.logOddsBoost('g4', 'g4|EC|EC:1.1.1.3', state) == 0.0d
        prior.logOddsBoost('g4', 'g4|EC|EC:2.2.2.2', state) == 1.2d
        prior.logOddsBoost('h2', 'h2|EC|EC:1.1.1.2', state) == 1.2d
        prior.operonEcReport.status == 'ok'
        prior.operonEcReport.n_placed_proteins == 9
        prior.operonEcReport.n_neighbourhoods_nonempty == 8 // all except g3 (singleton operon)
    }

    def "genes and bp window modes cross strand and >300-bp intergenic breaks on the same contig but never cross contigs"() {
        given:
        def state = buildBaseState()
        // g1 (mid 500) is anchor for M00001; g3 (mid 2700, 2 genes away) and g4 (mid 3600, 3 genes away, MINUS strand)
        // and h1 on chr2 (mid 1400) have candidate 1.1.1.2
        putClaim(state, 'g1|EC|EC:1.1.1.1', 0.80d)
        putClaim(state, 'g3|EC|EC:1.1.1.2', 0.35d)
        putClaim(state, 'g4|EC|EC:1.1.1.2', 0.35d)
        putClaim(state, 'h1|EC|EC:1.1.1.2', 0.35d)
        putClaim(state, 'h3|EC|EC:1.1.1.2', 0.35d)

        when: 'genes window with windowGenes = 2 (g1 reaches g2, g3 but not g4)'
        def priorGenes2 = new GenomicContextPrior(operonEcPrior: true, operonEcWindow: 'genes', operonEcWindowGenes: 2, operonEcWeight: 1.0d)
        priorGenes2.beginIteration(state)

        then:
        priorGenes2.logOddsBoost('g3', 'g3|EC|EC:1.1.1.2', state) == 1.0d
        priorGenes2.logOddsBoost('g4', 'g4|EC|EC:1.1.1.2', state) == 0.0d
        priorGenes2.logOddsBoost('h1', 'h1|EC|EC:1.1.1.2', state) == 0.0d

        when: 'bp window with windowBp = 3200 (g1 mid 500 reaches g3 mid 2700 and g4 mid 3600, dist 3100 <= 3200)'
        def priorBp = new GenomicContextPrior(operonEcPrior: true, operonEcWindow: 'bp', operonEcWindowBp: 3200, operonEcWeight: 1.0d)
        priorBp.beginIteration(state)

        then:
        priorBp.logOddsBoost('g3', 'g3|EC|EC:1.1.1.2', state) == 1.0d
        priorBp.logOddsBoost('g4', 'g4|EC|EC:1.1.1.2', state) == 1.0d
        priorBp.logOddsBoost('h1', 'h1|EC|EC:1.1.1.2', state) == 0.0d
    }

    def "anchor below 0.5 likelihood does not count even if posterior is above 0.5; likelihood >= 0.5 counts"() {
        given:
        def state = buildBaseState()
        // g1 has likelihood 0.49 (< 0.5) but posterior 0.90 -> must NOT anchor
        putClaim(state, 'g1|EC|EC:1.1.1.1', 0.49d, 0.90d)
        putClaim(state, 'g2|EC|EC:1.1.1.2', 0.35d)
        // h1 has likelihood exactly 0.50 -> MUST anchor h2
        putClaim(state, 'h1|EC|EC:1.1.1.1', 0.50d, 0.50d)
        putClaim(state, 'h2|EC|EC:1.1.1.2', 0.35d)

        def prior = new GenomicContextPrior(operonEcPrior: true)

        when:
        prior.beginIteration(state)

        then:
        prior.logOddsBoost('g2', 'g2|EC|EC:1.1.1.2', state) == 0.0d
        prior.logOddsBoost('h2', 'h2|EC|EC:1.1.1.2', state) == 1.0d
    }

    def "a gene is never its own anchor, while e' == e on a distinct neighbour is allowed"() {
        given:
        def state = buildBaseState()
        // g1 has strong 1.1.1.1 and weak 1.1.1.2; g2 has no claims -> g1 cannot boost itself
        putClaim(state, 'g1|EC|EC:1.1.1.1', 0.95d)
        putClaim(state, 'g1|EC|EC:1.1.1.2', 0.30d)
        // On chr2: h1 has strong 1.1.1.1 and h2 has weak 1.1.1.1 (same EC step e' == e on distinct gene)
        putClaim(state, 'h1|EC|EC:1.1.1.1', 0.90d)
        putClaim(state, 'h2|EC|EC:1.1.1.1', 0.30d)

        def prior = new GenomicContextPrior(operonEcPrior: true)

        when:
        prior.beginIteration(state)

        then:
        prior.logOddsBoost('g1', 'g1|EC|EC:1.1.1.2', state) == 0.0d
        prior.logOddsBoost('h2', 'h2|EC|EC:1.1.1.1', state) == 1.0d
    }

    def "boosts only same-module ECs, never negative, and supports ModuleDefinitions orthology ECs"() {
        given:
        def state = buildBaseState()
        def md = new ModuleDefinitions()
        def mod3 = new ModuleDefinitions.ModuleDef(id: 'M00003', name: 'Mod 3')
        mod3.orthology['K00001'] = new ModuleDefinitions.KoInfo(ko: 'K00001', ec: ['EC:3.3.3.1', 'EC:3.3.3.-'])
        mod3.orthology['K00002'] = new ModuleDefinitions.KoInfo(ko: 'K00002', ec: ['3.3.3.2'])
        md.modules['M00003'] = mod3
        state.moduleDefinitions = md

        // g1 has strong M00001 (1.1.1.1) and strong M00003 (3.3.3.1)
        putClaim(state, 'g1|EC|EC:1.1.1.1', 0.90d)
        putClaim(state, 'g1|EC|EC:3.3.3.1', 0.90d)
        // g2 has M00002 candidate (2.2.2.1 -> different module, no boost), non-module candidate (9.9.9.9 -> no boost),
        // partial EC candidate (1.1.1.- -> no boost), and M00003 candidate (3.3.3.2 -> boosted)
        putClaim(state, 'g2|EC|EC:2.2.2.1', 0.35d)
        putClaim(state, 'g2|EC|EC:9.9.9.9', 0.35d)
        putClaim(state, 'g2|EC|EC:1.1.1.-', 0.35d)
        putClaim(state, 'g2|EC|EC:3.3.3.2', 0.35d)

        def prior = new GenomicContextPrior(operonEcPrior: true, operonEcWeight: 1.0d)

        when:
        prior.beginIteration(state)

        then:
        prior.logOddsBoost('g2', 'g2|EC|EC:2.2.2.1', state) == 0.0d
        prior.logOddsBoost('g2', 'g2|EC|EC:9.9.9.9', state) == 0.0d
        prior.logOddsBoost('g2', 'g2|EC|EC:1.1.1.-', state) == 0.0d
        prior.logOddsBoost('g2', 'g2|EC|EC:3.3.3.2', state) == 1.0d
        state.posteriorLogOdds.keySet().every { prior.logOddsBoost('g2', it, state) >= 0.0d }
    }

    def "gap multiplier and gap-only mode apply to candidates matching metabolicGaps in bare or EC: form"() {
        given:
        def state = buildBaseState()
        state.metabolicGaps = [
            new MetabolicGap(pathwayId: 'KEGG:M00001', reactionId: 'R2', ecNumber: '1.1.1.2 / EC:2.2.2.2')
        ]
        putClaim(state, 'g1|EC|EC:1.1.1.1', 0.90d)
        putClaim(state, 'g2|EC|EC:1.1.1.2', 0.30d) // matches gap
        putClaim(state, 'g2|EC|EC:1.1.1.3', 0.30d) // in M00001, but not a gap

        when: 'gapOnly = false: gap EC gets weight * alphaGapCtx, non-gap EC gets weight'
        def priorAll = new GenomicContextPrior(operonEcPrior: true, operonEcWeight: 1.0d, alphaGapCtx: 1.5d, operonEcGapOnly: false)
        priorAll.beginIteration(state)

        then:
        Math.abs(priorAll.logOddsBoost('g2', 'g2|EC|EC:1.1.1.2', state) - 1.5d) < 1e-12
        Math.abs(priorAll.logOddsBoost('g2', 'g2|EC|EC:1.1.1.3', state) - 1.0d) < 1e-12

        when: 'gapOnly = true: only the gap EC is boosted'
        def priorGapOnly = new GenomicContextPrior(operonEcPrior: true, operonEcWeight: 1.0d, alphaGapCtx: 1.5d, operonEcGapOnly: true)
        priorGapOnly.beginIteration(state)

        then:
        Math.abs(priorGapOnly.logOddsBoost('g2', 'g2|EC|EC:1.1.1.2', state) - 1.5d) < 1e-12
        priorGapOnly.logOddsBoost('g2', 'g2|EC|EC:1.1.1.3', state) == 0.0d
        priorGapOnly.operonEcReport.n_boosted_keys == 1
        priorGapOnly.operonEcReport.boosted[0].gap == true
    }

    def "random control is deterministic for a fixed seed, independent of map order, and never uses g's own neighbourhood"() {
        given:
        def state1 = buildBaseState()
        // Put anchor on g1 (operon {g1, g2}); candidate on g2; no anchor anywhere else
        putClaim(state1, 'g1|EC|EC:1.1.1.1', 0.95d)
        putClaim(state1, 'g2|EC|EC:1.1.1.2', 0.30d)
        // Put M00002 anchor on h3 (operon {h3, h4}) and M00002 candidate on g1, g2, g3, g4, g5, h1, h2
        putClaim(state1, 'h3|EC|EC:2.2.2.1', 0.95d)
        ['g1', 'g2', 'g3', 'g4', 'g5', 'h1', 'h2', 'h4'].each { String p ->
            putClaim(state1, "${p}|EC|EC:2.2.2.2", 0.30d)
        }

        // Build state2 with reversed protein insertion order in layout and maps
        def layout2 = new GenomeLayout('g')
        new ArrayList<>(state1.genomeLayout.byProtein.values()).reverse().each { layout2.add(it) }
        layout2.finishLoading()
        def state2 = new IntegrationState(new Genome(id: 'g'))
        state2.pathwayDatabase = buildModulePathwayDb()
        state2.genomeLayout = layout2
        new ArrayList<>(state1.likelihoodLogOdds.entrySet()).reverse().each {
            state2.likelihoodLogOdds[it.key] = it.value
            state2.posteriorLogOdds[it.key] = it.value
        }

        def prior1 = new GenomicContextPrior(operonEcPrior: true, operonEcAnchorControl: 'random', operonEcControlSeed: 20261104L)
        def prior2 = new GenomicContextPrior(operonEcPrior: true, operonEcAnchorControl: 'random', operonEcControlSeed: 20261104L)

        when:
        prior1.beginIteration(state1)
        prior2.beginIteration(state2)

        then: 'g2 never gets its own operon partner g1 as anchor under random control'
        prior1.logOddsBoost('g2', 'g2|EC|EC:1.1.1.2', state1) == 0.0d
        and: 'h4 never gets its own operon partner h3 as anchor under random control'
        prior1.logOddsBoost('h4', 'h4|EC|EC:2.2.2.2', state1) == 0.0d
        and: 'results and reports are identical regardless of map insertion order'
        prior1.operonEcReport == prior2.operonEcReport
        state1.posteriorLogOdds.keySet().every { String k ->
            String pid = IntegrationState.splitFunctionKey(k)[0]
            prior1.logOddsBoost(pid, k, state1) == prior2.logOddsBoost(pid, k, state2)
        }
    }

    def "flag off boosts no EC keys and leaves GO boosts identical whether flag is off or on; no_layout is reported cleanly"() {
        given:
        def mkState = {
            def st = buildBaseState()
            st.operons = [['g1', 'g2']]
            putClaim(st, 'g1|GO|GO:0006412', 0.95d)
            putClaim(st, 'g2|GO|GO:0003735', 0.30d)
            putClaim(st, 'g1|EC|EC:1.1.1.1', 0.95d)
            putClaim(st, 'g2|EC|EC:1.1.1.2', 0.30d)
            st
        }
        def stateOff = mkState()
        def stateOn = mkState()
        def priorOff = new GenomicContextPrior(operonEcPrior: false)
        def priorOn = new GenomicContextPrior(operonEcPrior: true)

        when:
        priorOff.beginIteration(stateOff)
        priorOn.beginIteration(stateOn)

        then: 'flag off does not boost EC candidate; flag on does'
        priorOff.logOddsBoost('g2', 'g2|EC|EC:1.1.1.2', stateOff) == 0.0d
        priorOn.logOddsBoost('g2', 'g2|EC|EC:1.1.1.2', stateOn) == 1.0d
        and: 'GO logOddsBoost is identical with and without the flag'
        priorOff.logOddsBoost('g2', 'g2|GO|GO:0003735', stateOff) > 0.0d
        priorOff.logOddsBoost('g2', 'g2|GO|GO:0003735', stateOff) ==
            priorOn.logOddsBoost('g2', 'g2|GO|GO:0003735', stateOn)
        priorOff.logOddsBoost('g1', 'g1|GO|GO:0006412', stateOff) ==
            priorOn.logOddsBoost('g1', 'g1|GO|GO:0006412', stateOn)

        when: 'flag on with null genomeLayout'
        def stateNoLayout = mkState()
        stateNoLayout.genomeLayout = null
        def priorNoLayout = new GenomicContextPrior(operonEcPrior: true)
        priorNoLayout.beginIteration(stateNoLayout)

        then:
        priorNoLayout.logOddsBoost('g2', 'g2|EC|EC:1.1.1.2', stateNoLayout) == 0.0d
        priorNoLayout.operonEcReport.status == 'no_layout'
        priorNoLayout.operonEcReport.n_placed_proteins == 0
        priorNoLayout.operonEcReport.n_boosted_keys == 0
    }

    private static void putClaimLogOdds(IntegrationState state, String fkey, double likeLo, Double postLo = null) {
        double pLo = postLo != null ? postLo.doubleValue() : likeLo
        state.likelihoodLogOdds[fkey] = likeLo
        state.posteriorLogOdds[fkey] = pLo
    }

    def "competition none gives the same boost map and report as not setting the option"() {
        given:
        def mk = {
            def st = buildBaseState()
            putClaim(st, 'g1|EC|EC:1.1.1.1', 0.90d)
            putClaim(st, 'g2|EC|EC:1.1.1.2', 0.35d)
            putClaim(st, 'g2|EC|EC:1.1.1.3', 0.32d)
            putClaim(st, 'h1|EC|EC:1.1.1.1', 0.85d)
            putClaim(st, 'h2|EC|EC:1.1.1.2', 0.30d)
            st
        }
        def stateDefault = mk()
        def stateNone = mk()
        def sDefault = new OperonEcSupport(weight: 1.2d)
        def sNone = new OperonEcSupport(weight: 1.2d, competition: 'none', competitionMargin: 1.0d, relativeDelta: 0.1d)
        def mapper = new com.fasterxml.jackson.databind.ObjectMapper()

        when:
        Map<String, Double> bDefault = sDefault.boostsFor(stateDefault)
        Map<String, Double> bNone = sNone.boostsFor(stateNone)

        then:
        bDefault == bNone
        sDefault.lastReport == sNone.lastReport
        !sNone.lastReport.containsKey('competition')
        mapper.writeValueAsString(sDefault.lastReport) == mapper.writeValueAsString(sNone.lastReport)
    }

    def "exclusive mode on protein axis: two anchored candidates within margin block each other; beyond margin both boost; unanchored rival never blocks"() {
        given: 'g1 anchors M00001 on co-operonic g2; g2 has two M00001 candidates within margin 0.5'
        def stateBlocked = buildBaseState()
        putClaim(stateBlocked, 'g1|EC|EC:1.1.1.1', 0.90d)
        putClaimLogOdds(stateBlocked, 'g2|EC|EC:1.1.1.2', -0.5d)
        putClaimLogOdds(stateBlocked, 'g2|EC|EC:1.1.1.3', -0.8d) // |(-0.8) - (-0.5)| = 0.3 <= 0.5
        def priorBlocked = new GenomicContextPrior(
            operonEcPrior: true,
            operonEcWeight: 1.2d,
            operonEcCompetition: 'exclusive',
            operonEcCompetitionMargin: 0.5d
        )

        when:
        priorBlocked.beginIteration(stateBlocked)

        then: 'neither is boosted and n_blocked_protein_rival counts both'
        priorBlocked.logOddsBoost('g2', 'g2|EC|EC:1.1.1.2', stateBlocked) == 0.0d
        priorBlocked.logOddsBoost('g2', 'g2|EC|EC:1.1.1.3', stateBlocked) == 0.0d
        priorBlocked.operonEcReport.competition == 'exclusive'
        priorBlocked.operonEcReport.n_anchored_keys == 2
        priorBlocked.operonEcReport.n_blocked_protein_rival == 2
        priorBlocked.operonEcReport.n_blocked_gene_rival == 0
        priorBlocked.operonEcReport.n_blocked == 2
        priorBlocked.operonEcReport.n_relative_zero == 0
        priorBlocked.operonEcReport.n_boosted_keys == 0

        when: 'widen the gap beyond the margin (0.8 > 0.5) and add unanchored rivals within margin'
        def stateWide = buildBaseState()
        putClaim(stateWide, 'g1|EC|EC:1.1.1.1', 0.90d)
        putClaimLogOdds(stateWide, 'g2|EC|EC:1.1.1.2', -0.2d)
        putClaimLogOdds(stateWide, 'g2|EC|EC:1.1.1.3', -1.0d) // gap 0.8 > 0.5
        putClaimLogOdds(stateWide, 'g2|EC|EC:2.2.2.1', -0.25d) // M00002, unanchored on g2
        putClaimLogOdds(stateWide, 'g2|EC|EC:1.1.1.-', -0.22d) // partial EC, never anchored
        def priorWide = new GenomicContextPrior(
            operonEcPrior: true,
            operonEcWeight: 1.2d,
            operonEcCompetition: 'exclusive',
            operonEcCompetitionMargin: 0.5d
        )
        priorWide.beginIteration(stateWide)

        then: 'both anchored candidates are boosted with w and unanchored rivals never block'
        priorWide.logOddsBoost('g2', 'g2|EC|EC:1.1.1.2', stateWide) == 1.2d
        priorWide.logOddsBoost('g2', 'g2|EC|EC:1.1.1.3', stateWide) == 1.2d
        priorWide.operonEcReport.n_anchored_keys == 2
        priorWide.operonEcReport.n_blocked_protein_rival == 0
        priorWide.operonEcReport.n_blocked == 0
        priorWide.operonEcReport.n_boosted_keys == 2
        priorWide.operonEcReport.boosted.every { it.boost == 1.2d && it.boost_full == 1.2d }
    }

    def "exclusive mode on gene axis: anchored gene rival within margin blocks both; unplaced or unanchored does not block; Infinity margin blocks regardless of score"() {
        given: 'g2 (anchored by g1) and h2 (anchored by h1) both have candidate 1.1.1.2 within margin 0.5'
        def stateBlocked = buildBaseState()
        putClaim(stateBlocked, 'g1|EC|EC:1.1.1.1', 0.90d)
        putClaimLogOdds(stateBlocked, 'g2|EC|EC:1.1.1.2', -0.5d)
        putClaim(stateBlocked, 'h1|EC|EC:1.1.1.1', 0.90d)
        putClaimLogOdds(stateBlocked, 'h2|EC|EC:1.1.1.2', -0.8d)
        def priorBlocked = new GenomicContextPrior(
            operonEcPrior: true,
            operonEcWeight: 1.0d,
            operonEcCompetition: 'exclusive',
            operonEcCompetitionMargin: 0.5d
        )

        when:
        priorBlocked.beginIteration(stateBlocked)

        then: 'both g2 and h2 are blocked on the gene axis'
        priorBlocked.logOddsBoost('g2', 'g2|EC|EC:1.1.1.2', stateBlocked) == 0.0d
        priorBlocked.logOddsBoost('h2', 'h2|EC|EC:1.1.1.2', stateBlocked) == 0.0d
        priorBlocked.operonEcReport.n_anchored_keys == 2
        priorBlocked.operonEcReport.n_blocked_gene_rival == 2
        priorBlocked.operonEcReport.n_blocked_protein_rival == 0
        priorBlocked.operonEcReport.n_blocked == 2
        priorBlocked.operonEcReport.n_boosted_keys == 0

        when: 'rival gene is unplaced (u1) or placed but unanchored (g3 singleton operon, h2 without anchor on h1)'
        def stateUnanchored = buildBaseState()
        putClaim(stateUnanchored, 'g1|EC|EC:1.1.1.1', 0.90d)
        putClaimLogOdds(stateUnanchored, 'g2|EC|EC:1.1.1.2', -0.5d)
        putClaimLogOdds(stateUnanchored, 'g3|EC|EC:1.1.1.2', -0.5d) // placed singleton, unanchored
        putClaimLogOdds(stateUnanchored, 'h2|EC|EC:1.1.1.2', -0.5d) // placed in {h1, h2}, no anchor on h1
        putClaimLogOdds(stateUnanchored, 'unplaced_p|EC|EC:1.1.1.2', -0.5d) // not in layout
        def priorUnanchored = new GenomicContextPrior(
            operonEcPrior: true,
            operonEcWeight: 1.0d,
            operonEcCompetition: 'exclusive',
            operonEcCompetitionMargin: 0.5d
        )
        priorUnanchored.beginIteration(stateUnanchored)

        then: 'g2 is not blocked'
        priorUnanchored.logOddsBoost('g2', 'g2|EC|EC:1.1.1.2', stateUnanchored) == 1.0d
        priorUnanchored.operonEcReport.n_anchored_keys == 1
        priorUnanchored.operonEcReport.n_blocked_gene_rival == 0
        priorUnanchored.operonEcReport.n_blocked == 0
        priorUnanchored.operonEcReport.n_boosted_keys == 1

        when: 'margin is Infinity and h2 is anchored with a very distant score'
        def stateInf = buildBaseState()
        putClaim(stateInf, 'g1|EC|EC:1.1.1.1', 0.90d)
        putClaimLogOdds(stateInf, 'g2|EC|EC:1.1.1.2', -0.2d)
        putClaim(stateInf, 'h1|EC|EC:1.1.1.1', 0.90d)
        putClaimLogOdds(stateInf, 'h2|EC|EC:1.1.1.2', -15.0d)
        def priorInf = new GenomicContextPrior(
            operonEcPrior: true,
            operonEcWeight: 1.0d,
            operonEcCompetition: 'exclusive',
            operonEcCompetitionMargin: Double.POSITIVE_INFINITY
        )
        priorInf.beginIteration(stateInf)

        then: 'any anchored gene rival blocks regardless of score difference and report writes "Infinity"'
        priorInf.logOddsBoost('g2', 'g2|EC|EC:1.1.1.2', stateInf) == 0.0d
        priorInf.logOddsBoost('h2', 'h2|EC|EC:1.1.1.2', stateInf) == 0.0d
        priorInf.operonEcReport.competition_margin == 'Infinity'
        priorInf.operonEcReport.n_blocked_gene_rival == 2
        priorInf.operonEcReport.n_blocked == 2
        priorInf.operonEcReport.n_boosted_keys == 0
    }

    def "relative mode lifts candidate just above best unboosted rival up to w and skips candidates already winning or without rivals"() {
        when: '(a) best unboosted rival above k by 0.5 with weight 1.5, delta 0.1 -> boost 0.6'
        def stateA = buildBaseState()
        putClaim(stateA, 'g1|EC|EC:1.1.1.1', 0.90d)
        putClaimLogOdds(stateA, 'g2|EC|EC:1.1.1.2', -1.0d)
        putClaimLogOdds(stateA, 'g2|EC|EC:2.2.2.1', -0.5d) // unanchored protein rival, 0.5 above k
        putClaimLogOdds(stateA, 'g3|EC|EC:1.1.1.2', -0.7d) // unanchored gene rival, 0.3 above k
        def suppA = new OperonEcSupport(weight: 1.5d, competition: 'relative', competitionMargin: 1.0d, relativeDelta: 0.1d)
        Map<String, Double> boostsA = suppA.boostsFor(stateA)

        then:
        Math.abs(boostsA['g2|EC|EC:1.1.1.2'] - 0.6d) < 1e-9
        suppA.lastReport.n_anchored_keys == 1
        suppA.lastReport.n_relative_zero == 0
        suppA.lastReport.n_boosted_keys == 1
        Math.abs((suppA.lastReport.boosted[0].boost as double) - 0.6d) < 1e-9
        Math.abs((suppA.lastReport.boosted[0].boost_full as double) - 1.5d) < 1e-9
        Math.abs((suppA.lastReport.boosted[0].rival_score as double) - (-0.5d)) < 1e-9

        when: '(b) rival above k by 3.0 -> boost capped at w (1.5)'
        def stateB = buildBaseState()
        putClaim(stateB, 'g1|EC|EC:1.1.1.1', 0.90d)
        putClaimLogOdds(stateB, 'g2|EC|EC:1.1.1.2', -1.0d)
        putClaimLogOdds(stateB, 'g2|EC|EC:2.2.2.1', 2.0d) // 3.0 above k
        def suppB = new OperonEcSupport(weight: 1.5d, competition: 'relative', competitionMargin: 1.0d, relativeDelta: 0.1d)
        Map<String, Double> boostsB = suppB.boostsFor(stateB)

        then:
        Math.abs(boostsB['g2|EC|EC:1.1.1.2'] - 1.5d) < 1e-9
        Math.abs((suppB.lastReport.boosted[0].boost_full as double) - 1.5d) < 1e-9
        Math.abs((suppB.lastReport.boosted[0].rival_score as double) - 2.0d) < 1e-9

        when: '(c) k already above all rivals -> no boost, n_relative_zero = 1, key absent from map and boosted'
        def stateC = buildBaseState()
        putClaim(stateC, 'g1|EC|EC:1.1.1.1', 0.90d)
        putClaimLogOdds(stateC, 'g2|EC|EC:1.1.1.2', -0.2d)
        putClaimLogOdds(stateC, 'g2|EC|EC:2.2.2.1', -0.8d)
        putClaimLogOdds(stateC, 'g3|EC|EC:1.1.1.2', -0.5d)
        def suppC = new OperonEcSupport(weight: 1.5d, competition: 'relative', competitionMargin: 1.0d, relativeDelta: 0.1d)
        Map<String, Double> boostsC = suppC.boostsFor(stateC)

        then:
        !boostsC.containsKey('g2|EC|EC:1.1.1.2')
        boostsC.isEmpty()
        suppC.lastReport.n_anchored_keys == 1
        suppC.lastReport.n_relative_zero == 1
        suppC.lastReport.n_boosted_keys == 0
        (suppC.lastReport.boosted as List).isEmpty()

        when: '(d) no rivals at all -> no boost, n_relative_zero = 1'
        def stateD = buildBaseState()
        putClaim(stateD, 'g1|EC|EC:1.1.1.1', 0.90d)
        putClaimLogOdds(stateD, 'g2|EC|EC:1.1.1.2', -1.0d)
        def suppD = new OperonEcSupport(weight: 1.5d, competition: 'relative', competitionMargin: 1.0d, relativeDelta: 0.1d)
        Map<String, Double> boostsD = suppD.boostsFor(stateD)

        then:
        !boostsD.containsKey('g2|EC|EC:1.1.1.2')
        boostsD.isEmpty()
        suppD.lastReport.n_anchored_keys == 1
        suppD.lastReport.n_relative_zero == 1
        suppD.lastReport.n_boosted_keys == 0
        (suppD.lastReport.boosted as List).isEmpty()

        when: '(e) gap EC uses w = weight * alphaGapCtx cap'
        def stateE = buildBaseState()
        stateE.metabolicGaps = [
            new MetabolicGap(pathwayId: 'KEGG:M00001', reactionId: 'R2', ecNumber: 'EC:1.1.1.2')
        ]
        putClaim(stateE, 'g1|EC|EC:1.1.1.1', 0.90d)
        putClaimLogOdds(stateE, 'g2|EC|EC:1.1.1.2', -1.0d)
        putClaimLogOdds(stateE, 'g2|EC|EC:2.2.2.1', 2.0d) // 3.0 above k -> capped at w = 1.0 * 1.5 = 1.5
        def suppE = new OperonEcSupport(weight: 1.0d, alphaGapCtx: 1.5d, competition: 'relative', competitionMargin: 1.0d, relativeDelta: 0.1d)
        Map<String, Double> boostsE = suppE.boostsFor(stateE)

        then:
        Math.abs(boostsE['g2|EC|EC:1.1.1.2'] - 1.5d) < 1e-9
        Math.abs((suppE.lastReport.boosted[0].boost_full as double) - 1.5d) < 1e-9
        suppE.lastReport.boosted[0].gap == true
    }

    def "random anchor control combined with exclusive runs deterministically"() {
        given:
        def state1 = buildBaseState()
        putClaim(state1, 'g1|EC|EC:1.1.1.1', 0.95d)
        putClaim(state1, 'h3|EC|EC:2.2.2.1', 0.95d)
        ['g1', 'g2', 'g3', 'g4', 'g5', 'h1', 'h2', 'h4'].eachWithIndex { String p, int idx ->
            putClaimLogOdds(state1, "${p}|EC|EC:2.2.2.2", -1.2d + idx * 0.15d)
            putClaimLogOdds(state1, "${p}|EC|EC:1.1.1.2", -0.8d - idx * 0.1d)
        }

        def layout2 = new GenomeLayout('g')
        new ArrayList<>(state1.genomeLayout.byProtein.values()).reverse().each { layout2.add(it) }
        layout2.finishLoading()
        def state2 = new IntegrationState(new Genome(id: 'g'))
        state2.pathwayDatabase = buildModulePathwayDb()
        state2.genomeLayout = layout2
        new ArrayList<>(state1.likelihoodLogOdds.entrySet()).reverse().each {
            state2.likelihoodLogOdds[it.key] = it.value
            state2.posteriorLogOdds[it.key] = it.value
        }

        def prior1 = new GenomicContextPrior(
            operonEcPrior: true,
            operonEcAnchorControl: 'random',
            operonEcControlSeed: 20261104L,
            operonEcCompetition: 'exclusive',
            operonEcCompetitionMargin: 0.5d
        )
        def prior2 = new GenomicContextPrior(
            operonEcPrior: true,
            operonEcAnchorControl: 'random',
            operonEcControlSeed: 20261104L,
            operonEcCompetition: 'exclusive',
            operonEcCompetitionMargin: 0.5d
        )

        when:
        prior1.beginIteration(state1)
        prior2.beginIteration(state2)

        then:
        prior1.operonEcReport == prior2.operonEcReport
        state1.posteriorLogOdds.keySet().every { String k ->
            String pid = IntegrationState.splitFunctionKey(k)[0]
            prior1.logOddsBoost(pid, k, state1) == prior2.logOddsBoost(pid, k, state2)
        }
    }

    def "gapOnly combined with exclusive: a non-gap anchored rival still blocks a gap key within margin"() {
        given:
        def state = buildBaseState()
        state.metabolicGaps = [
            new MetabolicGap(pathwayId: 'KEGG:M00001', reactionId: 'R2', ecNumber: 'EC:1.1.1.2')
        ]
        putClaim(state, 'g1|EC|EC:1.1.1.1', 0.90d)
        putClaimLogOdds(state, 'g2|EC|EC:1.1.1.2', -0.5d) // gap EC, anchored
        putClaimLogOdds(state, 'g2|EC|EC:1.1.1.3', -0.7d) // non-gap EC in M00001, anchored, within margin 0.5

        def prior = new GenomicContextPrior(
            operonEcPrior: true,
            operonEcGapOnly: true,
            operonEcCompetition: 'exclusive',
            operonEcCompetitionMargin: 0.5d
        )

        when:
        prior.beginIteration(state)

        then:
        prior.logOddsBoost('g2', 'g2|EC|EC:1.1.1.2', state) == 0.0d
        prior.logOddsBoost('g2', 'g2|EC|EC:1.1.1.3', state) == 0.0d
        prior.operonEcReport.n_anchored_keys == 1
        prior.operonEcReport.n_blocked_protein_rival == 1
        prior.operonEcReport.n_blocked == 1
        prior.operonEcReport.n_boosted_keys == 0
    }
}
