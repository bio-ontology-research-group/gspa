package gspa.cli

import com.fasterxml.jackson.databind.ObjectMapper
import gspa.integration.EvidenceCombiner
import gspa.integration.IterativeRefiner
import gspa.integration.workflow.IntegrationWorkflowConfig
import picocli.CommandLine
import spock.lang.Specification

import java.nio.file.Files

class Stage1ConflictDefaultOnIdentitySpec extends Specification {
    File dir
    File ec2goFile
    final ObjectMapper mapper = new ObjectMapper()

    def setup() {
        File baseTmp = new File(System.getenv('TMPDIR') ?: '/home/leechuck/tmp')
        baseTmp.mkdirs()
        dir = Files.createTempDirectory(baseTmp.toPath(), 'gspa-stage1-conflict-default-on-').toFile()
        ec2goFile = new File(dir, 'ec2go.tsv')
        ec2goFile.text = 'EC:1.1.1.1\tGO:0001111\nEC:2.2.2.2\tGO:0002222\nEC:3.1.1.1\tGO:0003333\nEC:3.2.2.2\tGO:0004444\n'
    }

    def cleanup() {
        dir?.deleteDir()
    }

    private int execute(List<String> args, StringWriter err = new StringWriter()) {
        new CommandLine(new IntegrateCommand()).setErr(new PrintWriter(err)).execute(args as String[])
    }

    private Map normalizedLedger(File outFile) {
        Map ledger = mapper.readValue(new File(outFile.path + '.stages.json'), Map)
        (ledger.stages as List<Map>).each { Map st -> st.remove('elapsed_seconds') }
        ledger
    }

    private static Map evidenceStage(File outFile) {
        Map ledger = new ObjectMapper().readValue(new File(outFile.path + '.stages.json'), Map)
        (ledger.stages as List<Map>).find { it.name == 'evidence_integration' }
    }

    private static Map<String, Double> parseScores(File tsv) {
        Map<String, Double> scores = new LinkedHashMap<>()
        tsv.eachLine('UTF-8') { String line ->
            if (!line || line.startsWith('#') || line.startsWith('protein_id\t')) return
            String[] f = line.split('\t', -1)
            if (f.length >= 5) {
                scores["${f[0]}|${f[1]}|${f[2]}".toString()] = Double.parseDouble(f[4])
            }
        }
        scores
    }

    private static String claimLine(String pid, String ec, String source, String evType, double rawScore) {
        double cal = 1.0d / (1.0d + Math.exp(-(4.0d * rawScore - 2.0d)))
        new ObjectMapper().writeValueAsString([
            protein_id     : pid,
            function_type  : 'EC',
            function_id    : ec,
            evidence_type  : evType,
            source         : source,
            raw_score      : rawScore,
            calibrated_prob: cal,
        ])
    }

    def 'Stage 1 conflict ranking fix is on by default; --no-stage1-conflict-ranking-fix and workflow key false restore previous behaviour and override appropriately'() {
        given:
        File claimsFile = new File(dir, 'claims.jsonl')
        claimsFile.text = [
            claimLine('p1', 'EC:1.1.1.1', 'clean', 'PROTEIN_LM_EMBEDDING', 0.96d),
            claimLine('p1', 'EC:1.1.1.1', 'mapred', 'SEQUENCE_DEEPLEARNING', 0.95d),
            claimLine('p1', 'EC:1.1.1.1', 'deepectransformer', 'SEQUENCE_DEEPLEARNING', 0.94d),
            claimLine('p1', 'EC:2.2.2.2', 'topec', 'STRUCTURE_DEEPLEARNING', 0.88d),
            claimLine('p2', 'EC:3.1.1.1', 'clean', 'PROTEIN_LM_EMBEDDING', 0.90d),
            claimLine('p2', 'EC:3.2.2.2', 'clean', 'PROTEIN_LM_EMBEDDING', 0.75d),
        ].join('\n') + '\n'

        File cfgOff = new File(dir, 'off.json')
        cfgOff.text = '{"stage1ConflictRankingFix": false}'
        File cfgOn = new File(dir, 'on.json')
        cfgOn.text = '{"stage1ConflictRankingFix": true}'

        List<String> common = [
            '--claims', claimsFile.path,
            '--genome-id', 'g1',
            '--lite',
            '--ec2go', ec2goFile.path,
            '--enable-priors', 'none',
        ]
        List<String> explicitOnFlags = [
            '--stage1-conflict-ranking-fix',
            '--stage1-conflict-structure-weight', '0.60',
            '--stage1-conflict-second-opinion-bonus', '0.05',
        ]

        File outDefault = new File(dir, 'default.integrated.tsv')
        File outOn = new File(dir, 'on.integrated.tsv')
        File outNo = new File(dir, 'no.integrated.tsv')
        File outKeyOff = new File(dir, 'keyoff.integrated.tsv')
        File outKeyOnCliNo = new File(dir, 'keyon-clino.integrated.tsv')
        File outKeyOffCliOn = new File(dir, 'keyoff-clion.integrated.tsv')

        when:
        int c1 = execute(common + ['--out', outDefault.path])
        int c2 = execute(common + ['--out', outOn.path] + explicitOnFlags)
        int c3 = execute(common + ['--out', outNo.path, '--no-stage1-conflict-ranking-fix'])
        int c4 = execute(common + ['--out', outKeyOff.path, '--workflow-config', cfgOff.path])
        int c5 = execute(common + ['--out', outKeyOnCliNo.path, '--workflow-config', cfgOn.path, '--no-stage1-conflict-ranking-fix'])
        int c6 = execute(common + ['--out', outKeyOffCliOn.path, '--workflow-config', cfgOff.path, '--stage1-conflict-ranking-fix'])

        then: '(a) default output (table and stage ledger without times) equals explicit regression on flags'
        [c1, c2, c3, c4, c5, c6].every { it == 0 }
        outDefault.bytes == outOn.bytes
        normalizedLedger(outDefault) == normalizedLedger(outOn)
        Map evDefault = evidenceStage(outDefault)
        evDefault.stage1_conflict_ranking_fix == true
        evDefault.stage1_conflict_structure_weight == 0.60d
        evDefault.stage1_conflict_second_opinion_bonus == 0.05d
        evDefault.stage1_conflict_adjusted_proteins == 1
        evDefault.stage1_conflict_adjusted_keys == 1

        and: '(b) --no-stage1-conflict-ranking-fix equals workflow key stage1ConflictRankingFix: false with no conflict ledger note'
        outNo.bytes == outKeyOff.bytes
        normalizedLedger(outNo) == normalizedLedger(outKeyOff)
        !evidenceStage(outNo).containsKey('stage1_conflict_ranking_fix')
        !evidenceStage(outKeyOff).containsKey('stage1_conflict_ranking_fix')

        and: '(c) --no-stage1-conflict-ranking-fix wins over workflow file key stage1ConflictRankingFix: true, and --stage1-conflict-ranking-fix wins over false'
        outNo.bytes == outKeyOnCliNo.bytes
        normalizedLedger(outNo) == normalizedLedger(outKeyOnCliNo)
        !evidenceStage(outKeyOnCliNo).containsKey('stage1_conflict_ranking_fix')
        outDefault.bytes == outKeyOffCliOn.bytes
        normalizedLedger(outDefault) == normalizedLedger(outKeyOffCliOn)

        and: '(d) default resolves the p1 conflict inversion while leaving single-predictor p2 unchanged'
        outDefault.bytes != outNo.bytes
        Map<String, Double> scoresDefault = parseScores(outDefault)
        Map<String, Double> scoresNo = parseScores(outNo)
        scoresDefault['p1|EC|EC:1.1.1.1'] > scoresDefault['p1|EC|EC:2.2.2.2']
        scoresNo['p1|EC|EC:2.2.2.2'] > scoresNo['p1|EC|EC:1.1.1.1']
        scoresDefault['p2|EC|EC:3.1.1.1'] == scoresNo['p2|EC|EC:3.1.1.1']
        scoresDefault['p2|EC|EC:3.2.2.2'] == scoresNo['p2|EC|EC:3.2.2.2']
    }

    def 'EvidenceCombiner, IterativeRefiner, IntegrationWorkflowConfig, and IntegrateCommand all default stage1ConflictRankingFix to true'() {
        given:
        def combiner = new EvidenceCombiner()
        def refiner = new IterativeRefiner(combiner)
        def cfg = new IntegrationWorkflowConfig()
        def cmd = new IntegrateCommand()

        expect:
        combiner.conflictRankingFix
        combiner.stage1ConflictRankingFix
        combiner.conflictStructureWeight == 0.60d
        combiner.conflictSecondOpinionBonus == 0.05d
        refiner.stage1ConflictRankingFix

        cfg.stage1ConflictRankingFix
        cfg.stage1ConflictStructureWeight == 0.60d
        cfg.stage1ConflictSecondOpinionBonus == 0.05d

        cmd.stage1ConflictRankingFix
        cmd.stage1ConflictStructureWeight == 0.60d
        cmd.stage1ConflictSecondOpinionBonus == 0.05d
    }
}
