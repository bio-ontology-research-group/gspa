package gspa.integration

import gspa.model.Genome
import spock.lang.Specification

class PriorEngineSpec extends Specification {

    static class PriorA implements Prior {
        int beginCount = 0
        @Override String name() { 'prior_a' }
        @Override void beginIteration(IntegrationState state) { beginCount++ }
        @Override double logOddsBoost(String proteinId, String functionKey, IntegrationState state) { 0.25d }
        @Override Set<String> inputs() { Collections.emptySet() }
    }

    static class PriorB implements Prior {
        int beginCount = 0
        @Override String name() { 'prior_b' }
        @Override void beginIteration(IntegrationState state) { beginCount++ }
        @Override double logOddsBoost(String proteinId, String functionKey, IntegrationState state) {
            (functionKey.hashCode() & 1) == 0 ? 0.0d : -0.4d
        }
        @Override Set<String> inputs() { Collections.emptySet() }
    }

    static class PriorC implements Prior {
        int beginCount = 0
        @Override String name() { 'prior_c' }
        @Override void beginIteration(IntegrationState state) { beginCount++ }
        @Override double logOddsBoost(String proteinId, String functionKey, IntegrationState state) {
            proteinId.endsWith('0') ? 1.125d : 0.375d
        }
        @Override Set<String> inputs() { Collections.emptySet() }
    }

    static class PriorD implements Prior {
        int beginCount = 0
        @Override String name() { 'prior_d' }
        @Override void beginIteration(IntegrationState state) { beginCount++ }
        @Override double logOddsBoost(String proteinId, String functionKey, IntegrationState state) { -0.15d }
        @Override Set<String> inputs() { Collections.emptySet() }
    }

    static class PriorE implements Prior {
        int beginCount = 0
        @Override String name() { 'prior_e' }
        @Override void beginIteration(IntegrationState state) { beginCount++ }
        @Override double logOddsBoost(String proteinId, String functionKey, IntegrationState state) {
            functionKey.endsWith('5') ? 0.0d : 0.85d
        }
        @Override Set<String> inputs() { Collections.emptySet() }
    }

    static class PriorF implements Prior {
        int beginCount = 0
        @Override String name() { 'prior_f' }
        @Override void beginIteration(IntegrationState state) { beginCount++ }
        @Override double logOddsBoost(String proteinId, String functionKey, IntegrationState state) { 0.0d }
        @Override Set<String> inputs() { Collections.emptySet() }
    }

    static class PriorG implements Prior {
        int beginCount = 0
        @Override String name() { 'prior_g' }
        @Override void beginIteration(IntegrationState state) { beginCount++ }
        @Override double logOddsBoost(String proteinId, String functionKey, IntegrationState state) {
            (proteinId.length() + functionKey.length()) * 0.01d
        }
        @Override Set<String> inputs() { Collections.emptySet() }
    }

    def "totalBoost and perPriorBoost across 7 distinct Prior classes match exact hand-computed sums over 10,000 keys"() {
        given:
        def engine = new PriorEngine()
        def pA = new PriorA()
        def pB = new PriorB()
        def pC = new PriorC()
        def pD = new PriorD()
        def pE = new PriorE()
        def pF = new PriorF()
        def pG = new PriorG()

        engine.register(pA, 1.0d)
        engine.register(pB, 0.75d)
        engine.register(pC, 1.4d)
        engine.register(pD)          // default weight 1.0
        engine.register(pE, 2.1d)
        engine.register(pF, 3.0d)    // always returns 0.0 raw boost
        engine.register(pG, 0.6d)

        def priors = [pA, pB, pC, pD, pE, pF, pG]
        def weights = [1.0d, 0.75d, 1.4d, 1.0d, 2.1d, 3.0d, 0.6d]
        def state = new IntegrationState(new Genome(id: 'g'))

        when:
        engine.beginIteration(state)

        then:
        priors.every { it.beginCount == 1 }

        when:
        engine.beginIteration(state)

        then:
        priors.every { it.beginCount == 2 }

        and:
        for (int i = 0; i < 10_000; i++) {
            String pid = "prot_${i % 50}".toString()
            String fkey = "${pid}|GO|GO:${String.format('%07d', i)}".toString()

            double rawA = 0.25d
            double rawB = (fkey.hashCode() & 1) == 0 ? 0.0d : -0.4d
            double rawC = pid.endsWith('0') ? 1.125d : 0.375d
            double rawD = -0.15d
            double rawE = fkey.endsWith('5') ? 0.0d : 0.85d
            double rawF = 0.0d
            double rawG = (pid.length() + fkey.length()) * 0.01d

            double expectedSum = 0.0d
            expectedSum += 1.0d * rawA
            expectedSum += 0.75d * rawB
            expectedSum += 1.4d * rawC
            expectedSum += 1.0d * rawD
            expectedSum += 2.1d * rawE
            expectedSum += 3.0d * rawF
            expectedSum += 0.6d * rawG

            List<String> expectedNames = []
            Map<String, Double> expectedMap = new LinkedHashMap<>()
            expectedNames << 'prior_a'; expectedMap['prior_a'] = 1.0d * rawA
            if (rawB != 0.0d) { expectedNames << 'prior_b'; expectedMap['prior_b'] = 0.75d * rawB }
            expectedNames << 'prior_c'; expectedMap['prior_c'] = 1.4d * rawC
            expectedNames << 'prior_d'; expectedMap['prior_d'] = 1.0d * rawD
            if (rawE != 0.0d) { expectedNames << 'prior_e'; expectedMap['prior_e'] = 2.1d * rawE }
            expectedNames << 'prior_g'; expectedMap['prior_g'] = 0.6d * rawG

            double actualSum = engine.totalBoost(pid, fkey, state)
            assert actualSum == expectedSum

            Map<String, Double> actualMap = engine.perPriorBoost(pid, fkey, state)
            assert new ArrayList<String>(actualMap.keySet()) == expectedNames
            assert !actualMap.containsKey('prior_f')
            for (String name : expectedNames) {
                assert actualMap[name] == expectedMap[name]
            }
        }
    }
}
