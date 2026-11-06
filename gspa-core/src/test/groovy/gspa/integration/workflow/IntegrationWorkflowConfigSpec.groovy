package gspa.integration.workflow

import com.fasterxml.jackson.databind.ObjectMapper
import gspa.config.ConfigLoader
import gspa.config.GspaConfig
import spock.lang.Specification
import spock.lang.TempDir
import spock.lang.Unroll

class IntegrationWorkflowConfigSpec extends Specification {
    @TempDir File dir

    def 'the published key list is exactly the typed configuration schema'() {
        given:
        def published = new ObjectMapper().readValue(
            getClass().getResourceAsStream('/workflow/integration-workflow-config.keys.json'), List) as Set

        expect: 'web and Nextflow validate against this list, so it cannot drift from the class'
        new IntegrationWorkflowConfig().toMap().keySet() == published
    }

    def 'configuration survives a JSON round trip and rejects names it does not know'() {
        given:
        def config = new IntegrationWorkflowConfig(enabledPriors: 'essentiality', fbaMedium: 'LB',
            moduleFiles: [new File('m.tsv')], theta: [dark_matter: [bf_min: 3.0d]])
        File json = new File(dir, 'c.json')
        config.writeJson(json)

        expect:
        IntegrationWorkflowConfig.fromJson(json).toMap() == config.toMap()

        when:
        IntegrationWorkflowConfig.fromMap([enablePriors: 'x'])

        then:
        thrown(Exception)
    }

    @Unroll
    def 'invalid setting #name is rejected'() {
        when:
        new IntegrationWorkflowConfig(values).validate()

        then:
        def e = thrown(IllegalArgumentException)
        e.message.contains(fragment)

        where:
        name                     | values                                          | fragment
        'unknown prior'          | [enabledPriors: 'essentiality,homology']        | "Unknown prior 'homology'"
        'all is not a prior'     | [enabledPriors: 'all']                          | "Unknown prior 'all'"
        'enforcement mode'       | [enforceConsistencyMode: 'delete']              | 'enforce-consistency-mode'
        'dark matter mode'       | [darkMatterMode: 'everywhere']                  | 'dark-matter mode'
        'outer loop w/o suggester' | [iterateGapseq: true]                         | '--iterate-gapseq requires --dark-matter'
        'beam width'             | [beamWidth: 0]                                  | '--beam-width'
        'unknown gap prior mode' | [gapPriorContextMode: 'invalid']                | 'gap-prior-context-mode'
        'gap prior window <= 0'  | [gapPriorContextWindowBp: 0]                    | '--gap-prior-context-window-bp'
        'unknown operon ec win'  | [operonEcWindow: 'contig']                      | 'operon-ec-window'
        'operon ec genes < 1'    | [operonEcWindowGenes: 0]                        | '--operon-ec-window-genes'
        'operon ec bp < 1'       | [operonEcWindowBp: 0]                           | '--operon-ec-window-bp'
        'operon ec gap bp < 0'   | [operonEcOperonGapBp: -1]                       | '--operon-ec-operon-gap-bp'
        'operon ec weight < 0'   | [operonEcWeight: -0.1d]                         | '--operon-ec-weight'
        'unknown operon ec ctrl' | [operonEcAnchorControl: 'shuffled']             | 'operon-ec-anchor-control'
        'unknown operon ec comp' | [operonEcCompetition: 'invalid']                | 'operon-ec-competition'
        'operon ec margin < 0'   | [operonEcCompetitionMargin: -0.1d]              | '--operon-ec-competition-margin'
        'operon ec margin NaN'   | [operonEcCompetitionMargin: Double.NaN]         | '--operon-ec-competition-margin'
        'operon ec delta <= 0'   | [operonEcRelativeDelta: 0.0d]                   | '--operon-ec-relative-delta'
        'operon ec delta < 0'    | [operonEcRelativeDelta: -0.1d]                  | '--operon-ec-relative-delta'
        'operon ec delta Inf'    | [operonEcRelativeDelta: Double.POSITIVE_INFINITY] | '--operon-ec-relative-delta'
        's1c struct weight <= 0' | [stage1ConflictStructureWeight: 0.0d]           | '--stage1-conflict-structure-weight'
        's1c struct weight > 1'  | [stage1ConflictStructureWeight: 1.1d]           | '--stage1-conflict-structure-weight'
        's1c bonus < 0'          | [stage1ConflictSecondOpinionBonus: -0.01d]      | '--stage1-conflict-second-opinion-bonus'
        's1c bonus > 1'          | [stage1ConflictSecondOpinionBonus: 1.01d]       | '--stage1-conflict-second-opinion-bonus'
    }

    def 'operon EC prior configuration defaults and valid window/control/bound values pass validation'() {
        given:
        def cfg = new IntegrationWorkflowConfig()

        expect: 'defaults match specification'
        cfg.operonEcPrior
        cfg.operonEcWindow == 'bp'
        cfg.operonEcWindowGenes == 3
        cfg.operonEcWindowBp == 5000
        cfg.operonEcOperonGapBp == 300
        cfg.operonEcWeight == 1.5d
        !cfg.operonEcGapOnly
        cfg.operonEcAnchorControl == 'none'
        cfg.operonEcControlSeed == 20261104L
        cfg.operonEcCompetition == 'exclusive'
        cfg.operonEcCompetitionMargin == Double.POSITIVE_INFINITY
        cfg.operonEcRelativeDelta == 0.1d
        !cfg.stage1ConflictRankingFix
        cfg.stage1ConflictStructureWeight == 0.60d
        cfg.stage1ConflictSecondOpinionBonus == 0.05d

        when: 'valid window modes, control modes, competition modes, Infinity margin, and zero boundary for gap-bp and weight'
        ['operon', 'genes', 'bp'].each { String w ->
            ['none', 'random'].each { String ctrl ->
                ['none', 'exclusive', 'relative'].each { String comp ->
                    [0.0d, 1.0d, Double.POSITIVE_INFINITY].each { double margin ->
                        new IntegrationWorkflowConfig(
                            operonEcPrior: true,
                            operonEcWindow: w,
                            operonEcWindowGenes: 1,
                            operonEcWindowBp: 1,
                            operonEcOperonGapBp: 0,
                            operonEcWeight: 0.0d,
                            operonEcGapOnly: true,
                            operonEcAnchorControl: ctrl,
                            operonEcControlSeed: 42L,
                            operonEcCompetition: comp,
                            operonEcCompetitionMargin: margin,
                            operonEcRelativeDelta: 0.05d
                        ).validate()
                    }
                }
            }
        }

        then:
        noExceptionThrown()
    }

    def 'gap prior context mode validation checks required files and allows none without extra files'() {
        given:
        File rxnGraph = new File(dir, 'rxns.tsv')
        rxnGraph.text = 'id\tstoichiometry\tec_numbers\nr1\t-1:a:0:0;1:b:0:0\t1.1.1.1\n'

        when: 'mode none with no extra files passes'
        new IntegrationWorkflowConfig(gapPriorContextMode: 'none').validate()

        then:
        noExceptionThrown()

        when: 'mode pathway without groups file fails with a plain message'
        new IntegrationWorkflowConfig(gapPriorContextMode: 'pathway', reactionGraphFile: rxnGraph).validate()

        then:
        def ep = thrown(IllegalArgumentException)
        ep.message.contains('gapPriorPathwayGroupsFile')

        when: 'mode organism without organism reactions file fails with a plain message'
        new IntegrationWorkflowConfig(gapPriorContextMode: 'organism', reactionGraphFile: rxnGraph).validate()

        then:
        def eo = thrown(IllegalArgumentException)
        eo.message.contains('gapPriorOrganismReactionsFile')

        when: 'non-none mode without reactionGraphFile fails'
        new IntegrationWorkflowConfig(gapPriorContextMode: 'universal').validate()

        then:
        def eg = thrown(IllegalArgumentException)
        eg.message.contains('reactionGraphFile')
    }

    def 'a named reference file that does not exist is an error, not an absent prior'() {
        when:
        new IntegrationWorkflowConfig(operonsFile: new File(dir, 'none.tsv')).validate()

        then:
        thrown(IllegalArgumentException)
    }

    def 'inline theta overlays the theta file section by section'() {
        given:
        File file = new File(dir, 'theta.json')
        file.text = '{"max_iter": 4, "dark_matter": {"bf_min": 5.0, "gamma_in_p": 20.0}}'
        def config = new IntegrationWorkflowConfig(thetaFile: file, theta: [dark_matter: [bf_min: 7.0d]], damping: 0.25d)

        expect:
        config.resolveTheta() == [max_iter: 4, dark_matter: [bf_min: 7.0d, gamma_in_p: 20.0d], damping: 0.25d]
    }

    def 'an annotation run implies the same workflow settings as gspa integrate'() {
        given:
        def config = new GspaConfig()
        config.integration.maxIter = 3
        config.integration.darkMatter.enabled = true
        config.integration.darkMatter.mode = 'top-q'
        config.integration.darkMatter.bfMin = 4.0d
        config.integration.outerLoop.enabled = true
        config.integration.outerLoop.maxIter = 2
        config.quality.consistency.organismTaxon = 'bacteria'
        config.quality.completeness.profile = 'bacteria'
        config.integration.workflow.enabledPriors = 'consistency'
        config.integration.workflow.fbaMedium = 'LB'

        when:
        def w = IntegrationWorkflowConfig.fromGspa(config)

        then:
        w.maxIter == 3
        w.darkMatter && w.darkMatterMode == 'top-q'
        w.resolveTheta().dark_matter.bf_min == 4.0d
        w.iterateGapseq && w.maxGapseqIter == 2
        w.organismTaxon == 'bacteria'
        w.essentialProfile == 'bacteria'
        w.enabledPriors == 'consistency'
        w.fbaMedium == 'LB'
    }

    def 'the integration block of a YAML run configuration is read strictly'() {
        when:
        def config = ConfigLoader.loadFromString('''
integration:
  enabled: true
  workflow:
    enabledPriors: essentiality
    enforceStage2: true
''')

        then:
        config.integration.enabled
        config.integration.workflow.enforceStage2
        config.integration.workflow.enabledPriors == 'essentiality'

        when:
        ConfigLoader.loadFromString('''
integration:
  workflow:
    enablePriors: essentiality
''')

        then:
        thrown(Exception)
    }
}
