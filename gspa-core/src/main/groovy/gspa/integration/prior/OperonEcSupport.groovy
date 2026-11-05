package gspa.integration.prior

import gspa.integration.IntegrationState
import gspa.integration.MetabolicGap
import gspa.model.GenomeLayout
import gspa.model.ProteinLocus
import gspa.ontology.ModuleDefinitions
import gspa.ontology.PathwayGraph

/**
 * EC branch of {@link GenomicContextPrior}: boosts candidate enzyme numbers (EC) on a gene {@code g}
 * when another gene {@code h != g} in {@code g}'s genomic neighbourhood is already called at likelihood
 * probability {@code >= anchorThreshold} (default 0.5) for an enzyme number {@code e'} that belongs to
 * the same KEGG module as {@code e}.
 *
 * <p>Off by default ({@code --operon-ec-prior}). Never lowers a score and never creates a candidate.</p>
 */
class OperonEcSupport {

    static final String SCHEMA = 'gspa.operon-ec-prior/1'
    static final Set<String> VALID_WINDOWS = ['operon', 'genes', 'bp'].asImmutable()
    static final Set<String> VALID_CONTROLS = ['none', 'random'].asImmutable()
    static final Set<String> VALID_COMPETITION = ['none', 'exclusive', 'relative'].asImmutable()

    String window = 'operon'
    int windowGenes = 3
    int windowBp = 5000
    int operonGapBp = 300
    double anchorThreshold = 0.5d
    double weight = 1.0d
    double alphaGapCtx = 1.5d
    boolean gapOnly = false
    String anchorControl = 'none'
    long controlSeed = 20261104L
    String competition = 'none'
    double competitionMargin = 1.0d
    double relativeDelta = 0.1d

    private static class EcKeyInfo {
        final String fkey
        final String protein
        final String rawEc
        final String normEc
        final double score
        final boolean isGap
        boolean anchored = false
        boolean v1Eligible = false
        Set<String> sharedModules = null
        List<Map<String, String>> matchingAnchors = null

        EcKeyInfo(String fkey, String protein, String rawEc, String normEc, double score, boolean isGap) {
            this.fkey = fkey
            this.protein = protein
            this.rawEc = rawEc
            this.normEc = normEc
            this.score = score
            this.isGap = isGap
        }
    }

    Map<String, Object> lastReport = null

    private Object cachedModuleKey = null
    private Map<String, Set<String>> cachedEcToModules = null

    private Object cachedRunKey = null
    private Map<String, Double> cachedBoosts = null
    private Map<String, Object> cachedReport = null

    void resetCache() {
        cachedModuleKey = null
        cachedEcToModules = null
        cachedRunKey = null
        cachedBoosts = null
        cachedReport = null
        lastReport = null
    }

    /**
     * Normalise an EC identifier to bare four-part form without {@code -}.
     * Returns {@code null} for blank, partial, or non-four-part inputs.
     */
    static String normalizeEc(String raw) {
        if (raw == null) return null
        String s = raw.trim()
        if (s.regionMatches(true, 0, 'EC:', 0, 3)) {
            s = s.substring(3).trim()
        }
        if (s.isEmpty() || s.contains('-')) return null
        String[] parts = s.split('\\.', -1)
        if (parts.length != 4) return null
        for (String p : parts) {
            if (p.isEmpty() || p.contains('-')) return null
        }
        s
    }

    /**
     * Normalise a KEGG module identifier to {@code M\d{5}} (strips {@code KEGG:}).
     */
    static String normalizeModuleId(String raw) {
        if (raw == null) return null
        String s = raw.trim()
        if (s.startsWith('KEGG:')) {
            s = s.substring(5).trim()
        }
        (s ==~ /M\d{5}/) ? s : null
    }

    /**
     * Build (or return cached) normalised EC -> sorted set of normalised module IDs.
     */
    Map<String, Set<String>> ecToModules(IntegrationState state) {
        List<Object> modKey = [
            System.identityHashCode(state?.pathwayDatabase),
            state?.pathwayDatabase?.pathways?.size() ?: 0,
            System.identityHashCode(state?.moduleDefinitions),
            state?.moduleDefinitions?.modules?.size() ?: 0
        ]
        if (cachedEcToModules != null && cachedModuleKey == modKey) {
            return cachedEcToModules
        }

        Map<String, Set<String>> map = new TreeMap<>()
        if (state?.pathwayDatabase?.pathways != null) {
            for (Map.Entry<String, PathwayGraph> entry : state.pathwayDatabase.pathways.entrySet()) {
                String rawId = (entry.key ?: entry.value?.pathwayId)?.trim()
                if (rawId == null || !rawId.startsWith('KEGG:M')) continue
                String modId = normalizeModuleId(rawId)
                if (modId == null) continue
                PathwayGraph pw = entry.value
                if (pw?.reactionToEC == null) continue
                for (Collection<String> ecs : pw.reactionToEC.values()) {
                    if (ecs == null) continue
                    for (String rawEc : ecs) {
                        if (rawEc == null) continue
                        for (String tok : rawEc.split('[/,;\\s]+')) {
                            String ec = normalizeEc(tok)
                            if (ec != null) {
                                map.computeIfAbsent(ec, { new TreeSet<String>() }).add(modId)
                            }
                        }
                    }
                }
            }
        }
        if (state?.moduleDefinitions?.modules != null) {
            for (Map.Entry<String, ModuleDefinitions.ModuleDef> entry : state.moduleDefinitions.modules.entrySet()) {
                ModuleDefinitions.ModuleDef md = entry.value
                String modId = normalizeModuleId(md?.id ?: entry.key)
                if (modId == null || md?.orthology == null) continue
                for (ModuleDefinitions.KoInfo ko : md.orthology.values()) {
                    if (ko?.ec == null) continue
                    for (String rawEc : ko.ec) {
                        if (rawEc == null) continue
                        for (String tok : rawEc.split('[/,;\\s]+')) {
                            String ec = normalizeEc(tok)
                            if (ec != null) {
                                map.computeIfAbsent(ec, { new TreeSet<String>() }).add(modId)
                            }
                        }
                    }
                }
            }
        }

        cachedModuleKey = modKey
        cachedEcToModules = map
        map
    }

    static Set<String> extractGapEcs(IntegrationState state) {
        Set<String> gapEcs = new TreeSet<>()
        for (MetabolicGap gap : (state?.metabolicGaps ?: [])) {
            if (gap?.ecNumber) {
                for (String tok : gap.ecNumber.split('[/,;\\s]+')) {
                    String ec = normalizeEc(tok)
                    if (ec != null) gapEcs.add(ec)
                }
            }
        }
        gapEcs
    }

    /**
     * Build neighbourhood map N(g) for all placed proteins in {@code layout}.
     */
    Map<String, Set<String>> buildNeighbourhoods(GenomeLayout layout) {
        String normWindow = (window ?: 'operon').trim().toLowerCase(Locale.ROOT)
        if (!VALID_WINDOWS.contains(normWindow)) {
            throw new IllegalArgumentException("Unknown operon-ec-window '${window}'. Choose: ${VALID_WINDOWS.join(', ')}")
        }
        Map<String, Set<String>> neighbourhoods = new LinkedHashMap<>()
        if (layout == null) return neighbourhoods

        for (String pid : layout.byProtein.keySet()) {
            neighbourhoods[pid] = new LinkedHashSet<String>()
        }

        for (Map.Entry<String, List<ProteinLocus>> ce : layout.byContig.entrySet()) {
            List<ProteinLocus> loci = new ArrayList<>(ce.value ?: [])
            if (normWindow == 'operon') {
                loci.sort { ProteinLocus a, ProteinLocus b ->
                    int c = Integer.compare(a.start, b.start)
                    if (c != 0) return c
                    c = Integer.compare(a.end, b.end)
                    c != 0 ? c : (a.proteinId <=> b.proteinId)
                }
                List<List<ProteinLocus>> runs = new ArrayList<>()
                List<ProteinLocus> currentRun = null
                for (int i = 0; i < loci.size(); i++) {
                    ProteinLocus cur = loci[i]
                    if (currentRun == null) {
                        currentRun = new ArrayList<>()
                        currentRun << cur
                        runs << currentRun
                    } else {
                        ProteinLocus prev = currentRun[currentRun.size() - 1]
                        boolean sameStrand = prev.strand != null && cur.strand != null && prev.strand.isSameStrand(cur.strand)
                        int gap = cur.start - prev.end
                        if (sameStrand && gap <= operonGapBp) {
                            currentRun << cur
                        } else {
                            currentRun = new ArrayList<>()
                            currentRun << cur
                            runs << currentRun
                        }
                    }
                }
                for (List<ProteinLocus> run : runs) {
                    if (run.size() < 2) continue
                    for (ProteinLocus gLoc : run) {
                        Set<String> ng = neighbourhoods[gLoc.proteinId]
                        for (ProteinLocus hLoc : run) {
                            if (hLoc.proteinId != gLoc.proteinId) {
                                ng.add(hLoc.proteinId)
                            }
                        }
                    }
                }
            } else if (normWindow == 'genes') {
                loci.sort { ProteinLocus a, ProteinLocus b ->
                    int c = Integer.compare(a.midpoint(), b.midpoint())
                    if (c != 0) return c
                    c = Integer.compare(a.start, b.start)
                    if (c != 0) return c
                    c = Integer.compare(a.end, b.end)
                    c != 0 ? c : (a.proteinId <=> b.proteinId)
                }
                int wGenes = Math.max(1, windowGenes)
                for (int i = 0; i < loci.size(); i++) {
                    String gId = loci[i].proteinId
                    Set<String> ng = neighbourhoods[gId]
                    int lo = Math.max(0, i - wGenes)
                    int hi = Math.min(loci.size() - 1, i + wGenes)
                    for (int j = lo; j <= hi; j++) {
                        if (j != i && loci[j].proteinId != gId) {
                            ng.add(loci[j].proteinId)
                        }
                    }
                }
            } else if (normWindow == 'bp') {
                loci.sort { ProteinLocus a, ProteinLocus b ->
                    int c = Integer.compare(a.midpoint(), b.midpoint())
                    if (c != 0) return c
                    c = Integer.compare(a.start, b.start)
                    if (c != 0) return c
                    c = Integer.compare(a.end, b.end)
                    c != 0 ? c : (a.proteinId <=> b.proteinId)
                }
                int wBp = Math.max(1, windowBp)
                for (int i = 0; i < loci.size(); i++) {
                    ProteinLocus gLoc = loci[i]
                    String gId = gLoc.proteinId
                    int gMid = gLoc.midpoint()
                    Set<String> ng = neighbourhoods[gId]
                    for (int j = 0; j < loci.size(); j++) {
                        if (j != i && loci[j].proteinId != gId && Math.abs(loci[j].midpoint() - gMid) <= wBp) {
                            ng.add(loci[j].proteinId)
                        }
                    }
                }
            }
        }
        neighbourhoods
    }

    /**
     * Compute (or reuse cached) per-functionKey log-odds boosts and populate {@link #lastReport}.
     */
    Map<String, Double> boostsFor(IntegrationState state, Double alphaGapCtxOverride = null) {
        double effectiveAlphaGapCtx = alphaGapCtxOverride != null ? alphaGapCtxOverride.doubleValue() : this.alphaGapCtx
        String normWindow = (window ?: 'operon').trim().toLowerCase(Locale.ROOT)
        String normControl = (anchorControl ?: 'none').trim().toLowerCase(Locale.ROOT)
        String normCompetition = (competition ?: 'none').trim().toLowerCase(Locale.ROOT)
        if (!VALID_WINDOWS.contains(normWindow)) {
            throw new IllegalArgumentException("Unknown operon-ec-window '${window}'. Choose: ${VALID_WINDOWS.join(', ')}")
        }
        if (!VALID_CONTROLS.contains(normControl)) {
            throw new IllegalArgumentException("Unknown operon-ec-anchor-control '${anchorControl}'. Choose: ${VALID_CONTROLS.join(', ')}")
        }
        if (!VALID_COMPETITION.contains(normCompetition)) {
            throw new IllegalArgumentException("Unknown operon-ec-competition '${competition}'. Choose: ${VALID_COMPETITION.join(', ')}")
        }
        if (Double.isNaN(competitionMargin) || competitionMargin < 0.0d) {
            throw new IllegalArgumentException("--operon-ec-competition-margin must be >= 0 and not NaN")
        }
        if (!Double.isFinite(relativeDelta) || relativeDelta <= 0.0d) {
            throw new IllegalArgumentException("--operon-ec-relative-delta must be finite and > 0")
        }

        List<Object> runKey = [
            System.identityHashCode(state),
            System.identityHashCode(state?.genomeLayout),
            state?.genomeLayout?.size() ?: -1,
            System.identityHashCode(state?.pathwayDatabase),
            state?.pathwayDatabase?.pathways?.size() ?: 0,
            System.identityHashCode(state?.moduleDefinitions),
            state?.moduleDefinitions?.modules?.size() ?: 0,
            state?.metabolicGaps?.size() ?: 0,
            state?.likelihoodLogOdds?.size() ?: 0,
            state?.posteriorLogOdds?.size() ?: 0,
            normWindow,
            windowGenes,
            windowBp,
            operonGapBp,
            anchorThreshold,
            weight,
            effectiveAlphaGapCtx,
            gapOnly,
            normControl,
            controlSeed,
            normCompetition,
            competitionMargin,
            relativeDelta
        ]
        if (cachedBoosts != null && cachedReport != null && cachedRunKey == runKey) {
            lastReport = cachedReport
            return cachedBoosts
        }

        Map<String, Set<String>> ecMods = ecToModules(state)
        Set<String> gapEcs = extractGapEcs(state)
        Object marginReportVal = Double.isInfinite(competitionMargin) ? 'Infinity' : Double.valueOf(competitionMargin)

        if (state?.genomeLayout == null) {
            Map<String, Object> rep = new LinkedHashMap<String, Object>([
                schema                   : SCHEMA,
                status                   : 'no_layout',
                window                   : normWindow,
                window_genes             : windowGenes,
                window_bp                : windowBp,
                operon_gap_bp            : operonGapBp,
                weight                   : weight,
                alpha_gap_ctx            : effectiveAlphaGapCtx,
                gap_only                 : gapOnly,
                anchor_control           : normControl,
                control_seed             : controlSeed,
                n_placed_proteins        : 0,
                n_neighbourhoods_nonempty: 0,
                n_module_ecs             : ecMods.size(),
                n_gap_ecs                : gapEcs.size(),
                n_anchor_genes           : 0,
                n_boosted_keys           : 0,
            ])
            if (normCompetition != 'none') {
                rep.put('competition', normCompetition)
                rep.put('competition_margin', marginReportVal)
                rep.put('relative_delta', relativeDelta)
                rep.put('n_anchored_keys', 0)
                rep.put('n_blocked_protein_rival', 0)
                rep.put('n_blocked_gene_rival', 0)
                rep.put('n_blocked', 0)
                rep.put('n_relative_zero', 0)
            }
            rep.put('boosted', new ArrayList<Map<String, Object>>())
            cachedRunKey = runKey
            cachedBoosts = Collections.emptyMap()
            cachedReport = rep
            lastReport = rep
            return cachedBoosts
        }

        GenomeLayout layout = state.genomeLayout
        Map<String, Set<String>> neighbourhoods = buildNeighbourhoods(layout)
        int nPlacedProteins = layout.size()
        int nNeighbourhoodsNonempty = neighbourhoods.values().count { !it.isEmpty() } as int

        // Collect all function keys present in the state, indexed by protein
        Set<String> allFunctionKeys = new LinkedHashSet<>()
        if (state.posteriorLogOdds != null) allFunctionKeys.addAll(state.posteriorLogOdds.keySet())
        if (state.likelihoodLogOdds != null) allFunctionKeys.addAll(state.likelihoodLogOdds.keySet())

        Map<String, List<String>> ecKeysByProtein = new LinkedHashMap<>()
        for (String fkey : allFunctionKeys) {
            String[] parts = IntegrationState.splitFunctionKey(fkey)
            if (parts == null || parts[1] != 'EC') continue
            ecKeysByProtein.computeIfAbsent(parts[0], { new ArrayList<String>() }) << fkey
        }

        // Compute anchor ECs for each placed protein from likelihoods (>= anchorThreshold and in ecMods)
        Map<String, Set<String>> anchorEcsByProtein = new LinkedHashMap<>()
        int nAnchorGenes = 0
        for (String pid : layout.byProtein.keySet()) {
            Set<String> anchorEcs = new TreeSet<>()
            for (String fkey : (ecKeysByProtein.get(pid) ?: Collections.<String>emptyList())) {
                String[] parts = IntegrationState.splitFunctionKey(fkey)
                if (parts == null || parts[1] != 'EC') continue
                String normEc = normalizeEc(parts[2])
                if (normEc == null || !ecMods.containsKey(normEc)) continue
                if (state.getLikelihoodProbability(fkey) >= anchorThreshold) {
                    anchorEcs.add(normEc)
                }
            }
            anchorEcsByProtein[pid] = anchorEcs
            if (!anchorEcs.isEmpty()) nAnchorGenes++
        }

        // Determine effective anchor neighbourhood for each placed protein (none vs random control)
        Map<String, Set<String>> effectiveNeighbourhoods = new LinkedHashMap<>()
        if (normControl == 'none') {
            effectiveNeighbourhoods.putAll(neighbourhoods)
        } else {
            List<String> placedSorted = new ArrayList<>(layout.byProtein.keySet()).sort()
            for (String g : layout.byProtein.keySet()) {
                Set<String> ng = neighbourhoods.get(g) ?: Collections.<String>emptySet()
                Random rng = new Random(controlSeed * 31L + (long) g.hashCode())
                Set<String> chosen = Collections.emptySet()
                if (!placedSorted.isEmpty()) {
                    for (int draw = 0; draw < 100; draw++) {
                        String gStar = placedSorted[rng.nextInt(placedSorted.size())]
                        if (gStar == g) continue
                        Set<String> ngStar = neighbourhoods.get(gStar) ?: Collections.<String>emptySet()
                        if (ngStar.contains(g)) continue
                        if (!Collections.disjoint(ngStar, ng)) continue
                        Set<String> copy = new LinkedHashSet<>(ngStar)
                        copy.remove(g)
                        chosen = copy
                        break
                    }
                }
                effectiveNeighbourhoods[g] = chosen
            }
        }

        // Boost EC keys
        Map<String, Double> boosts = new LinkedHashMap<>()
        List<Map<String, Object>> boostedRecords = new ArrayList<>()
        int nAnchoredKeys = 0
        int nBlockedProteinRival = 0
        int nBlockedGeneRival = 0
        int nBlocked = 0
        int nRelativeZero = 0

        if (normCompetition == 'none') {
            for (String fkey : allFunctionKeys) {
                String[] parts = IntegrationState.splitFunctionKey(fkey)
                if (parts == null || parts[1] != 'EC') continue
                String g = parts[0]
                if (!layout.byProtein.containsKey(g)) continue
                String e = normalizeEc(parts[2])
                if (e == null) continue
                Set<String> eModules = ecMods.get(e)
                if (eModules == null || eModules.isEmpty()) continue
                boolean isGap = gapEcs.contains(e)
                if (gapOnly && !isGap) continue

                Set<String> effN = effectiveNeighbourhoods.get(g)
                if (effN == null || effN.isEmpty()) continue

                Set<String> sharedModules = new TreeSet<>()
                List<Map<String, String>> matchingAnchors = new ArrayList<>()
                for (String h : effN) {
                    if (h == g) continue
                    Set<String> hEcs = anchorEcsByProtein.get(h)
                    if (hEcs == null || hEcs.isEmpty()) continue
                    for (String ePrime : hEcs) {
                        Set<String> hModules = ecMods.get(ePrime)
                        if (hModules == null || hModules.isEmpty()) continue
                        boolean shares = false
                        for (String m : eModules) {
                            if (hModules.contains(m)) {
                                sharedModules.add(m)
                                shares = true
                            }
                        }
                        if (shares) {
                            matchingAnchors << [protein: h, ec: ePrime]
                        }
                    }
                }

                if (!matchingAnchors.isEmpty()) {
                    double bVal = Math.max(0.0d, Math.max(0.0d, weight) * (isGap ? Math.max(0.0d, effectiveAlphaGapCtx) : 1.0d))
                    boosts.merge(fkey, bVal, { a, b -> Math.max(a as double, b as double) })
                    matchingAnchors.sort { Map<String, String> a, Map<String, String> b ->
                        int c = a.protein <=> b.protein
                        c != 0 ? c : (a.ec <=> b.ec)
                    }
                    List<Map<String, String>> topAnchors = matchingAnchors
                        .unique(false) { Map<String, String> m -> "${m.protein}\t${m.ec}".toString() }
                        .take(5)
                    boostedRecords << ([
                        protein: g,
                        ec     : e,
                        boost  : bVal,
                        gap    : isGap,
                        modules: new ArrayList<String>(sharedModules),
                        anchors: topAnchors,
                    ] as Map<String, Object>)
                }
            }
        } else {
            List<EcKeyInfo> allEcInfos = new ArrayList<>()
            Map<String, List<EcKeyInfo>> ecInfosByProtein = new LinkedHashMap<>()
            Map<String, List<EcKeyInfo>> ecInfosByNormEc = new LinkedHashMap<>()

            for (String fkey : allFunctionKeys) {
                String[] parts = IntegrationState.splitFunctionKey(fkey)
                if (parts == null || parts[1] != 'EC') continue
                String g = parts[0]
                String rawEc = parts[2]
                String normEc = normalizeEc(rawEc)
                double score = state.getLikelihoodLogOdds(fkey)
                boolean isGap = normEc != null && gapEcs.contains(normEc)
                EcKeyInfo info = new EcKeyInfo(fkey, g, rawEc, normEc, score, isGap)
                allEcInfos << info
                ecInfosByProtein.computeIfAbsent(g, { new ArrayList<EcKeyInfo>() }) << info
                if (normEc != null) {
                    ecInfosByNormEc.computeIfAbsent(normEc, { new ArrayList<EcKeyInfo>() }) << info
                }
            }

            // Evaluate anchored(k) and v1-eligible(k) for all EC keys (anchored ignores gapOnly)
            for (EcKeyInfo info : allEcInfos) {
                if (!layout.byProtein.containsKey(info.protein) || info.normEc == null) continue
                Set<String> eModules = ecMods.get(info.normEc)
                if (eModules == null || eModules.isEmpty()) continue
                Set<String> effN = effectiveNeighbourhoods.get(info.protein)
                if (effN == null || effN.isEmpty()) continue

                Set<String> sharedModules = new TreeSet<>()
                List<Map<String, String>> matchingAnchors = new ArrayList<>()
                for (String h : effN) {
                    if (h == info.protein) continue
                    Set<String> hEcs = anchorEcsByProtein.get(h)
                    if (hEcs == null || hEcs.isEmpty()) continue
                    for (String ePrime : hEcs) {
                        Set<String> hModules = ecMods.get(ePrime)
                        if (hModules == null || hModules.isEmpty()) continue
                        boolean shares = false
                        for (String m : eModules) {
                            if (hModules.contains(m)) {
                                sharedModules.add(m)
                                shares = true
                            }
                        }
                        if (shares) {
                            matchingAnchors << [protein: h, ec: ePrime]
                        }
                    }
                }
                if (!matchingAnchors.isEmpty()) {
                    info.anchored = true
                    info.v1Eligible = !gapOnly || info.isGap
                    info.sharedModules = sharedModules
                    info.matchingAnchors = matchingAnchors
                }
            }

            // Compute exclusive-eligible set X and blocked counts
            Set<String> exclusiveEligibleKeys = new LinkedHashSet<>()
            List<EcKeyInfo> exclusiveEligibleInfos = new ArrayList<>()
            for (EcKeyInfo info : allEcInfos) {
                if (!info.v1Eligible) continue
                nAnchoredKeys++
                boolean blockedByProt = false
                for (EcKeyInfo r : (ecInfosByProtein.get(info.protein) ?: Collections.<EcKeyInfo>emptyList())) {
                    if (r.fkey == info.fkey) continue
                    boolean diffEc = (info.normEc != null) ? (r.normEc != info.normEc) : (r.rawEc != info.rawEc)
                    if (!diffEc) continue
                    if (r.anchored && (Double.isInfinite(competitionMargin) || Math.abs(r.score - info.score) <= competitionMargin)) {
                        blockedByProt = true
                        break
                    }
                }
                boolean blockedByGene = false
                if (info.normEc != null) {
                    for (EcKeyInfo r : (ecInfosByNormEc.get(info.normEc) ?: Collections.<EcKeyInfo>emptyList())) {
                        if (r.protein == info.protein) continue
                        if (r.anchored && (Double.isInfinite(competitionMargin) || Math.abs(r.score - info.score) <= competitionMargin)) {
                            blockedByGene = true
                            break
                        }
                    }
                }
                if (blockedByProt) nBlockedProteinRival++
                if (blockedByGene) nBlockedGeneRival++
                if (blockedByProt || blockedByGene) {
                    nBlocked++
                } else {
                    exclusiveEligibleKeys.add(info.fkey)
                    exclusiveEligibleInfos.add(info)
                }
            }

            // Compute boosts for exclusive-eligible keys X
            for (EcKeyInfo info : exclusiveEligibleInfos) {
                double wVal = Math.max(0.0d, Math.max(0.0d, weight) * (info.isGap ? Math.max(0.0d, effectiveAlphaGapCtx) : 1.0d))
                double bVal = wVal
                Double maxRivalScore = null

                if (normCompetition == 'relative') {
                    for (EcKeyInfo r : (ecInfosByProtein.get(info.protein) ?: Collections.<EcKeyInfo>emptyList())) {
                        if (r.fkey == info.fkey) continue
                        boolean diffEc = (info.normEc != null) ? (r.normEc != info.normEc) : (r.rawEc != info.rawEc)
                        if (!diffEc) continue
                        if (exclusiveEligibleKeys.contains(r.fkey)) continue
                        if (maxRivalScore == null || r.score > maxRivalScore.doubleValue()) {
                            maxRivalScore = Double.valueOf(r.score)
                        }
                    }
                    if (info.normEc != null) {
                        for (EcKeyInfo r : (ecInfosByNormEc.get(info.normEc) ?: Collections.<EcKeyInfo>emptyList())) {
                            if (r.protein == info.protein) continue
                            if (exclusiveEligibleKeys.contains(r.fkey)) continue
                            if (maxRivalScore == null || r.score > maxRivalScore.doubleValue()) {
                                maxRivalScore = Double.valueOf(r.score)
                            }
                        }
                    }
                    if (maxRivalScore == null || maxRivalScore.doubleValue() < info.score) {
                        bVal = 0.0d
                    } else {
                        bVal = Math.min(wVal, maxRivalScore.doubleValue() - info.score + relativeDelta)
                        if (bVal <= 0.0d) bVal = 0.0d
                    }
                    if (bVal <= 0.0d) {
                        nRelativeZero++
                        continue
                    }
                }

                boosts.merge(info.fkey, bVal, { a, b -> Math.max(a as double, b as double) })
                info.matchingAnchors.sort { Map<String, String> a, Map<String, String> b ->
                    int c = a.protein <=> b.protein
                    c != 0 ? c : (a.ec <=> b.ec)
                }
                List<Map<String, String>> topAnchors = info.matchingAnchors
                    .unique(false) { Map<String, String> m -> "${m.protein}\t${m.ec}".toString() }
                    .take(5)
                Map<String, Object> rec = new LinkedHashMap<String, Object>()
                rec.put('protein', info.protein)
                rec.put('ec', info.normEc)
                rec.put('boost', bVal)
                rec.put('boost_full', wVal)
                if (normCompetition == 'relative') {
                    rec.put('rival_score', maxRivalScore)
                }
                rec.put('gap', info.isGap)
                rec.put('modules', new ArrayList<String>(info.sharedModules))
                rec.put('anchors', topAnchors)
                boostedRecords << rec
            }
        }

        boostedRecords.sort { Map<String, Object> a, Map<String, Object> b ->
            int c = (a.protein as String) <=> (b.protein as String)
            c != 0 ? c : ((a.ec as String) <=> (b.ec as String))
        }

        Map<String, Object> rep = new LinkedHashMap<String, Object>([
            schema                   : SCHEMA,
            status                   : 'ok',
            window                   : normWindow,
            window_genes             : windowGenes,
            window_bp                : windowBp,
            operon_gap_bp            : operonGapBp,
            weight                   : weight,
            alpha_gap_ctx            : effectiveAlphaGapCtx,
            gap_only                 : gapOnly,
            anchor_control           : normControl,
            control_seed             : controlSeed,
            n_placed_proteins        : nPlacedProteins,
            n_neighbourhoods_nonempty: nNeighbourhoodsNonempty,
            n_module_ecs             : ecMods.size(),
            n_gap_ecs                : gapEcs.size(),
            n_anchor_genes           : nAnchorGenes,
            n_boosted_keys           : boosts.size(),
        ])
        if (normCompetition != 'none') {
            rep.put('competition', normCompetition)
            rep.put('competition_margin', marginReportVal)
            rep.put('relative_delta', relativeDelta)
            rep.put('n_anchored_keys', nAnchoredKeys)
            rep.put('n_blocked_protein_rival', nBlockedProteinRival)
            rep.put('n_blocked_gene_rival', nBlockedGeneRival)
            rep.put('n_blocked', nBlocked)
            rep.put('n_relative_zero', nRelativeZero)
        }
        rep.put('boosted', boostedRecords)

        cachedRunKey = runKey
        cachedBoosts = boosts
        cachedReport = rep
        lastReport = rep
        boosts
    }
}
