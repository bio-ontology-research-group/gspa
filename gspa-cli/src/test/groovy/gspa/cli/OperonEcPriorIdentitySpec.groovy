package gspa.cli

import com.fasterxml.jackson.databind.ObjectMapper
import picocli.CommandLine
import spock.lang.Specification

import java.nio.file.Files

class OperonEcPriorIdentitySpec extends Specification {
    File dir
    ContextFixtures fx
    File modulesFile
    File ec2goFile
    final ObjectMapper mapper = new ObjectMapper()

    def setup() {
        File baseTmp = new File(System.getenv('TMPDIR') ?: '/home/leechuck/tmp')
        baseTmp.mkdirs()
        dir = Files.createTempDirectory(baseTmp.toPath(), 'gspa-operon-ec-prior-').toFile()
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

    def 'no option vs explicit defaults of every new option with the flag off are byte-for-byte identical'() {
        given:
        def files = fx.genome('g1')
        File gaps = new File(dir, 'g1.gaps.jsonl')
        gaps.text = '{"pathway_id":"KEGG:M00001","reaction_id":"r2","ec_number":"EC:2.2.2.2","go_term":"GO:0002222"}\n'

        File outUnchanged = new File(dir, 'unchanged.integrated.tsv')
        File outDefaults = new File(dir, 'defaults.integrated.tsv')

        List<String> commonArgs = [
            '--claims', files.claims.path,
            '--genome-id', 'g1',
            '--lite',
            '--gaps', gaps.path,
            '--ec2go', ec2goFile.path,
            '--modules', modulesFile.path,
            '--genome-layout', files.layout.path,
        ]

        when:
        int codeUnchanged = execute(commonArgs + ['--out', outUnchanged.path, '--no-operon-ec-prior'])
        int codeDefaults = execute(commonArgs + [
            '--out', outDefaults.path,
            '--no-operon-ec-prior',
            '--operon-ec-window', 'operon',
            '--operon-ec-window-genes', '3',
            '--operon-ec-window-bp', '5000',
            '--operon-ec-operon-gap-bp', '300',
            '--operon-ec-weight', '1.0',
            '--operon-ec-anchor-control', 'none',
            '--operon-ec-control-seed', '20261104',
        ])

        then:
        codeUnchanged == 0
        codeDefaults == 0
        outUnchanged.isFile()
        outDefaults.isFile()
        outUnchanged.bytes == outDefaults.bytes
        outUnchanged.text == outDefaults.text
        normalizedLedger(outUnchanged) == normalizedLedger(outDefaults)
        !new File(outUnchanged.path + '.operon-ec-prior.json').exists()
        !new File(outDefaults.path + '.operon-ec-prior.json').exists()
    }

    def 'flag on with an operon fixture raises the boosted EC candidate score and writes .operon-ec-prior.json with status ok'() {
        given:
        def files = fx.genome('g1')
        File outOff = new File(dir, 'off.integrated.tsv')
        File outOn = new File(dir, 'on.integrated.tsv')

        List<String> commonArgs = [
            '--claims', files.claims.path,
            '--genome-id', 'g1',
            '--lite',
            '--ec2go', ec2goFile.path,
            '--modules', modulesFile.path,
            '--genome-layout', files.layout.path,
        ]

        when:
        int codeOff = execute(commonArgs + ['--out', outOff.path, '--no-operon-ec-prior'])
        int codeOn = execute(commonArgs + [
            '--out', outOn.path,
            '--operon-ec-prior',
            '--operon-ec-window', 'operon',
            '--operon-ec-weight', '1.0',
            '--operon-ec-competition', 'none',
        ])

        then:
        codeOff == 0
        codeOn == 0
        Map<String, Double> scoresOff = parseScores(outOff)
        Map<String, Double> scoresOn = parseScores(outOn)
        scoresOn['p3|EC|EC:2.2.2.2'] > scoresOff['p3|EC|EC:2.2.2.2']
        outOn.text.contains('genomic_context:')

        and: 'report file is written with expected schema and status ok'
        File reportFile = new File(outOn.path + '.operon-ec-prior.json')
        reportFile.isFile()
        Map report = mapper.readValue(reportFile, Map)
        report.schema == 'gspa.operon-ec-prior/1'
        report.status == 'ok'
        report.window == 'operon'
        report.window_genes == 3
        report.window_bp == 5000
        report.operon_gap_bp == 300
        report.weight == 1.0d
        report.alpha_gap_ctx == 1.5d
        report.gap_only == false
        report.anchor_control == 'none'
        report.control_seed == 20261104
        report.n_placed_proteins == 8
        report.n_neighbourhoods_nonempty == 8
        report.n_module_ecs == 3
        report.n_anchor_genes == 2
        report.n_boosted_keys == 1
        List<Map> boosted = report.boosted as List<Map>
        boosted == [[
            protein: 'p3',
            ec     : '2.2.2.2',
            boost  : 1.0d,
            gap    : false,
            modules: ['M00001'],
            anchors: [[protein: 'p2', ec: '1.1.1.1']],
        ]]

        and: 'stage ledger records the scalar fields on evidence_integration'
        Map ledger = mapper.readValue(new File(outOn.path + '.stages.json'), Map)
        Map evStage = (ledger.stages as List<Map>).find { it.name == 'evidence_integration' }
        evStage.status == 'executed'
        evStage.window == 'operon'
        evStage.n_boosted_keys == 1
    }

    def 'batch-manifest runs honour --operon-ec-prior and write per-genome .operon-ec-prior.json'() {
        given:
        def g1 = fx.genome('g1')
        File out1 = new File(dir, 'batch-g1.integrated.tsv')
        File manifest = new File(dir, 'batch.tsv')
        manifest.text = fx.row('g1', g1, out1) + '\n'

        when:
        int code = execute([
            '--batch-manifest', manifest.path,
            '--batch-threads', '1',
            '--lite',
            '--ec2go', ec2goFile.path,
            '--modules', modulesFile.path,
            '--operon-ec-prior',
            '--operon-ec-weight', '1.25',
        ])

        then:
        code == 0
        File reportFile = new File(out1.path + '.operon-ec-prior.json')
        reportFile.isFile()
        Map report = mapper.readValue(reportFile, Map)
        report.status == 'ok'
        report.weight == 1.25d
        report.n_boosted_keys == 1
        report.boosted[0].boost == 1.25d
    }

    def 'competition modes: none is byte-identical to flag alone; exclusive with flag off is byte-identical to default; exclusive with flag on writes competition report keys'() {
        given:
        def files = fx.genome('g1')
        File outDefaultOff = new File(dir, 'default-off.integrated.tsv')
        File outExclOff = new File(dir, 'excl-off.integrated.tsv')
        File outPriorAlone = new File(dir, 'prior-alone.integrated.tsv')
        File outPriorNone = new File(dir, 'prior-none.integrated.tsv')
        File outPriorExcl = new File(dir, 'prior-excl.integrated.tsv')

        List<String> commonArgs = [
            '--claims', files.claims.path,
            '--genome-id', 'g1',
            '--lite',
            '--ec2go', ec2goFile.path,
            '--modules', modulesFile.path,
            '--genome-layout', files.layout.path,
        ]

        when:
        int cDefaultOff = execute(commonArgs + ['--out', outDefaultOff.path, '--no-operon-ec-prior'])
        int cExclOff = execute(commonArgs + ['--out', outExclOff.path, '--no-operon-ec-prior', '--operon-ec-competition', 'exclusive'])
        int cPriorAlone = execute(commonArgs + ['--out', outPriorAlone.path, '--operon-ec-prior', '--operon-ec-window', 'operon', '--operon-ec-weight', '1.0'])
        int cPriorNone = execute(commonArgs + ['--out', outPriorNone.path, '--operon-ec-prior', '--operon-ec-window', 'operon', '--operon-ec-weight', '1.0', '--operon-ec-competition', 'none'])
        int cPriorExcl = execute(commonArgs + [
            '--out', outPriorExcl.path,
            '--operon-ec-prior',
            '--operon-ec-window', 'operon',
            '--operon-ec-weight', '1.0',
            '--operon-ec-competition', 'exclusive',
            '--operon-ec-competition-margin', 'Infinity',
        ])

        then: 'with --no-operon-ec-prior, passing --operon-ec-competition exclusive leaves output byte-identical to off run'
        cDefaultOff == 0
        cExclOff == 0
        outDefaultOff.bytes == outExclOff.bytes
        normalizedLedger(outDefaultOff) == normalizedLedger(outExclOff)
        !new File(outExclOff.path + '.operon-ec-prior.json').exists()

        and: 'explicit --operon-ec-competition exclusive --operon-ec-competition-margin Infinity matches the default competition settings, while none omits competition report keys'
        cPriorAlone == 0
        cPriorNone == 0
        outPriorAlone.bytes == outPriorExcl.bytes
        new File(outPriorAlone.path + '.operon-ec-prior.json').bytes ==
            new File(outPriorExcl.path + '.operon-ec-prior.json').bytes
        normalizedLedger(outPriorAlone) == normalizedLedger(outPriorExcl)
        outPriorNone.bytes == outPriorExcl.bytes
        !mapper.readValue(new File(outPriorNone.path + '.operon-ec-prior.json'), Map).containsKey('competition')

        and: 'with exclusive on, the run succeeds and the report and ledger carry the new keys'
        cPriorExcl == 0
        File exclReportFile = new File(outPriorExcl.path + '.operon-ec-prior.json')
        exclReportFile.isFile()
        Map exclReport = mapper.readValue(exclReportFile, Map)
        exclReport.status == 'ok'
        exclReport.competition == 'exclusive'
        exclReport.competition_margin == 'Infinity'
        exclReport.relative_delta == 0.1d
        exclReport.n_anchored_keys == 1
        exclReport.n_blocked_protein_rival == 0
        exclReport.n_blocked_gene_rival == 0
        exclReport.n_blocked == 0
        exclReport.n_relative_zero == 0
        exclReport.n_boosted_keys == 1
        exclReport.boosted[0].boost == 1.0d
        exclReport.boosted[0].boost_full == 1.0d

        Map exclLedger = normalizedLedger(outPriorExcl)
        Map evStage = (exclLedger.stages as List<Map>).find { it.name == 'evidence_integration' }
        evStage.competition == 'exclusive'
        evStage.competition_margin == 'Infinity'
        evStage.relative_delta == 0.1d
    }
}
