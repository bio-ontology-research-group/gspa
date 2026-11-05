package gspa.cli

import com.fasterxml.jackson.databind.ObjectMapper
import gspa.integration.workflow.IntegrationWorkflowConfig
import picocli.CommandLine
import spock.lang.Specification

import java.nio.file.Files

class OperonDefaultOnIdentitySpec extends Specification {
    File dir
    ContextFixtures fx
    File modulesFile
    File ec2goFile
    final ObjectMapper mapper = new ObjectMapper()

    def setup() {
        File baseTmp = new File(System.getenv('TMPDIR') ?: '/home/leechuck/tmp')
        baseTmp.mkdirs()
        dir = Files.createTempDirectory(baseTmp.toPath(), 'gspa-operon-default-on-').toFile()
        fx = new ContextFixtures(dir)
        ec2goFile = new File(dir, 'ec2go.tsv')
        ec2goFile.text = 'EC:1.1.1.1\tGO:0001111\nEC:2.2.2.2\tGO:0002222\nEC:3.3.3.3\tGO:0003333\nEC:4.4.4.4\tGO:0004444\n'
        modulesFile = new File(dir, 'kegg_modules.tsv')
        modulesFile.text = [
            'pathway_id\tpathway_name\tgo_term\treaction_id\tec_number\tdepends_on',
            'KEGG:M00001\tGlycolysis\tGO:0001111\tRXN-M00001-1\tEC:1.1.1.1\t',
            'KEGG:M00001\tGlycolysis\tGO:0002222\tRXN-M00001-2\tEC:2.2.2.2\t',
            'KEGG:M00002\tOther module\tGO:0004444\tRXN-M00002-1\tEC:4.4.4.4\t',
        ].join('\n') + '\n'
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

    def 'operon EC support is on by default (matching the regression on arm); --no-operon-ec-prior and workflow key false restore the previous behaviour and win over file key true'() {
        given:
        def files = fx.genome('g1')
        File cfgOff = new File(dir, 'off.json')
        cfgOff.text = '{"operonEcPrior": false}'
        File cfgOn = new File(dir, 'on.json')
        cfgOn.text = '{"operonEcPrior": true}'

        List<String> common = [
            '--claims', files.claims.path,
            '--genome-id', 'g1',
            '--lite',
            '--ec2go', ec2goFile.path,
            '--modules', modulesFile.path,
            '--genome-layout', files.layout.path,
        ]
        List<String> explicitOnFlags = [
            '--operon-ec-prior',
            '--operon-ec-window', 'bp',
            '--operon-ec-window-bp', '5000',
            '--operon-ec-weight', '1.5',
            '--operon-ec-competition', 'exclusive',
            '--operon-ec-competition-margin', 'Infinity',
        ]

        File outDefault = new File(dir, 'default.integrated.tsv')
        File outOn = new File(dir, 'on.integrated.tsv')
        File outNo = new File(dir, 'no.integrated.tsv')
        File outKeyOff = new File(dir, 'keyoff.integrated.tsv')
        File outKeyOnCliNo = new File(dir, 'keyon-clino.integrated.tsv')

        when:
        int c1 = execute(common + ['--out', outDefault.path])
        int c2 = execute(common + ['--out', outOn.path] + explicitOnFlags)
        int c3 = execute(common + ['--out', outNo.path, '--no-operon-ec-prior'])
        int c4 = execute(common + ['--out', outKeyOff.path, '--workflow-config', cfgOff.path])
        int c5 = execute(common + ['--out', outKeyOnCliNo.path, '--workflow-config', cfgOn.path, '--no-operon-ec-prior'])

        then: '(a) default output (table, operon report, stage ledger without times) equals explicit regression on flags'
        [c1, c2, c3, c4, c5].every { it == 0 }
        outDefault.bytes == outOn.bytes
        File repDefault = new File(outDefault.path + '.operon-ec-prior.json')
        File repOn = new File(outOn.path + '.operon-ec-prior.json')
        repDefault.isFile()
        repOn.isFile()
        repDefault.bytes == repOn.bytes
        normalizedLedger(outDefault) == normalizedLedger(outOn)
        Map evDefault = evidenceStage(outDefault)
        evDefault.operon_ec_prior == true
        evDefault.operon_ec_status == 'ok'
        evDefault.window == 'bp'
        evDefault.window_bp == 5000
        evDefault.weight == 1.5d
        evDefault.competition == 'exclusive'
        evDefault.competition_margin == 'Infinity'
        evDefault.n_boosted_keys == 1

        and: '(b) --no-operon-ec-prior equals workflow key operonEcPrior: false with no operon report file and no operon ledger note'
        outNo.bytes == outKeyOff.bytes
        normalizedLedger(outNo) == normalizedLedger(outKeyOff)
        !new File(outNo.path + '.operon-ec-prior.json').exists()
        !new File(outKeyOff.path + '.operon-ec-prior.json').exists()
        !evidenceStage(outNo).containsKey('operon_ec_prior')
        !evidenceStage(outKeyOff).containsKey('operon_ec_prior')

        and: '(c) --no-operon-ec-prior wins over workflow file key operonEcPrior: true'
        outNo.bytes == outKeyOnCliNo.bytes
        normalizedLedger(outNo) == normalizedLedger(outKeyOnCliNo)
        !new File(outKeyOnCliNo.path + '.operon-ec-prior.json').exists()
        !evidenceStage(outKeyOnCliNo).containsKey('operon_ec_prior')

        and: '(d) default differs from off on the fixture (the boosted EC candidate scores higher)'
        outDefault.bytes != outNo.bytes
        parseScores(outDefault)['p3|EC|EC:2.2.2.2'] > parseScores(outNo)['p3|EC|EC:2.2.2.2']
    }

    def 'without a genome layout, default output is byte-for-byte identical to --no-operon-ec-prior (no report file, no ledger note)'() {
        given:
        def files = fx.genome('g1')
        List<String> noLayoutArgs = [
            '--claims', files.claims.path,
            '--genome-id', 'g1',
            '--lite',
            '--ec2go', ec2goFile.path,
            '--modules', modulesFile.path,
        ]
        File outDefault = new File(dir, 'nolayout-default.integrated.tsv')
        File outOff = new File(dir, 'nolayout-off.integrated.tsv')

        when:
        int cDefault = execute(noLayoutArgs + ['--out', outDefault.path])
        int cOff = execute(noLayoutArgs + ['--out', outOff.path, '--no-operon-ec-prior'])

        then:
        cDefault == 0
        cOff == 0
        outDefault.bytes == outOff.bytes
        normalizedLedger(outDefault) == normalizedLedger(outOff)
        !new File(outDefault.path + '.operon-ec-prior.json').exists()
        !new File(outOff.path + '.operon-ec-prior.json').exists()
        !evidenceStage(outDefault).containsKey('operon_ec_prior')
        !evidenceStage(outOff).containsKey('operon_ec_prior')
    }

    def 'IntegrateCommand and IntegrationWorkflowConfig both default the operon EC prior to the regression on arm'() {
        given:
        def cfg = new IntegrationWorkflowConfig()
        def cmd = new IntegrateCommand()

        expect:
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

        cmd.operonEcPrior
        cmd.operonEcWindow == 'bp'
        cmd.operonEcWindowGenes == 3
        cmd.operonEcWindowBp == 5000
        cmd.operonEcOperonGapBp == 300
        cmd.operonEcWeight == 1.5d
        !cmd.operonEcGapOnly
        cmd.operonEcAnchorControl == 'none'
        cmd.operonEcControlSeed == 20261104L
        cmd.operonEcCompetition == 'exclusive'
        cmd.operonEcCompetitionMargin == Double.POSITIVE_INFINITY
        cmd.operonEcRelativeDelta == 0.1d
    }
}
