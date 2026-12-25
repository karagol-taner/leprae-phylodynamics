import os, sys, csv, json, math, random, xml.etree.ElementTree as ET
from io import StringIO
from importlib import import_module
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
cfg = import_module("00_config")

STRICT_CHAIN = 50000000
STRICT_SAMPLE = 10000
RELAXED_CHAIN = 50000000
RELAXED_SAMPLE = 10000
SKYLINE_CHAIN = 70000000
REPLICATE_CHAINS = 4
SKYLINE_GROUPS = 5
INIT_SEED = 1729

def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        elif name:
            seqs[name].append(line)
    return {k: "".join(v) for k, v in seqs.items()}

def count_log_rows(log_path):
    if not os.path.exists(log_path):
        return 0
    return sum(1 for l in open(log_path) if l.strip() and not l.startswith("#") and not l.startswith("Sample"))

def build_starting_chronogram(rooted_nwk_path, target_taxa_set, tip_midpoints, init_rate=7.0e-9):
    if not rooted_nwk_path or not os.path.exists(rooted_nwk_path):
        return None
    from Bio import Phylo
    tr = Phylo.read(rooted_nwk_path, "newick")
    for term in list(tr.get_terminals()):
        if term.name not in target_taxa_set:
            tr.prune(term)
    present = {t.name for t in tr.get_terminals()}
    if present != set(target_taxa_set):
        return None
    max_date = max(tip_midpoints[n] for n in target_taxa_set)
    node_h = {}

    def set_heights(cl):
        cl.confidence = None
        cl.comment = None
        if cl.is_terminal():
            h = max(0.0, round(max_date - tip_midpoints[cl.name], 4))
            node_h[id(cl)] = h
            return h
        child_hs = []
        for ch in cl.clades:
            ch_h = set_heights(ch)
            bl_yr = max(3.0, (ch.branch_length or 0.0) / init_rate)
            child_hs.append(ch_h + bl_yr)
        h = round(max(child_hs) + 1.0, 4)
        node_h[id(cl)] = h
        for ch in cl.clades:
            ch.branch_length = round(max(0.5, h - node_h[id(ch)]), 4)
        return h

    set_heights(tr.root)
    tr.root.branch_length = None
    buf = StringIO()
    Phylo.write(tr, buf, "newick")
    return buf.getvalue().strip()

def write_beast_xml(path, taxa, dates, cohort_of, weights, clock="ucld", tree_prior="constant", rooted_nwk=None):
    sq_tips = sorted(n for n in taxa if cohort_of.get(n) == "modern_uk_squirrel")
    uk_hist_tips = sorted(n for n in taxa if cohort_of.get(n) in ("ancient_uk_human", "ancient_uk_squirrel"))
    joint_uk_sq = sorted(set(sq_tips) | set(uk_hist_tips))

    chain_len = SKYLINE_CHAIN if tree_prior == "skyline" else (STRICT_CHAIN if clock == "strict" else RELAXED_CHAIN)
    sample_every = STRICT_SAMPLE if clock == "strict" else RELAXED_SAMPLE
    tip_mid = {n: round(0.5 * (dates[n][0] + dates[n][1]), 1) for n in taxa}
    init_nwk = build_starting_chronogram(rooted_nwk, set(taxa), tip_mid)

    n_branches = 2 * len(taxa) - 2
    init_rates = " ".join("1.00000" for _ in range(n_branches))

    base = os.path.basename(path)[:-4]
    with open(path, "w") as x:
        W = x.write
        W('<?xml version="1.0" encoding="UTF-8" standalone="no"?>\n')
        W('<beast beautitemplate="Standard" namespace="beast.pkgmgmt:beast.base.core'
          ':beast.base.inference:beast.base.inference.operator:beast.base.inference.distribution'
          ':beast.base.evolution.alignment:beast.base.evolution.tree.coalescent:beast.base.util'
          ':beast.base.evolution.nuc:beast.base.evolution.operator'
          ':beast.base.evolution.sitemodel:beast.base.evolution.substitutionmodel'
          ':beast.base.evolution.likelihood:beast.base.evolution.tree'
          ':beast.base.evolution.branchratemodel:orc.operators:orc.ner:orc.consoperators" version="2.7">\n')

        W('  <data id="alignment" name="alignment" dataType="nucleotide">\n')
        for n, s in taxa.items():
            W(f'    <sequence id="seq_{n}" taxon="{n}" totalcount="4" value="{s}"/>\n')
        W('  </data>\n')

        trait = ",\n      ".join(f"{n}={tip_mid[n]:.1f}" for n in taxa)
        W(f'  <run id="mcmc" spec="beast.base.inference.MCMC" chainLength="{chain_len}">\n')
        W(f'    <state id="state" storeEvery="{sample_every}">\n')
        W('      <tree id="Tree.t:alignment" spec="beast.base.evolution.tree.Tree" name="stateNode">\n')
        W(f'        <trait id="dateTrait.t:alignment" spec="beast.base.evolution.tree.TraitSet" '
          f'traitname="date" value="{trait}">\n')
        W('          <taxa id="TaxonSet.alignment" spec="TaxonSet">\n')
        for n in sorted(taxa):
            W(f'            <taxon id="{n}" spec="Taxon"/>\n')
        W('          </taxa>\n')
        W('        </trait>\n')
        W('        <taxonset idref="TaxonSet.alignment"/>\n')
        W('      </tree>\n')
        W('      <parameter id="clockRate.c" name="stateNode" lower="1.0E-10" upper="1.0E-5">7.0E-9</parameter>\n')
        W('      <parameter id="gammaShape.s" name="stateNode" lower="0.01" upper="100.0">0.2</parameter>\n')
        W('      <parameter id="freqParameter.s" dimension="4" lower="0.0" upper="1.0" name="stateNode">0.25</parameter>\n')
        W('      <parameter id="rateAC.s" name="stateNode" lower="0.0">1.0</parameter>\n')
        W('      <parameter id="rateAG.s" name="stateNode" lower="0.0">3.5</parameter>\n')
        W('      <parameter id="rateAT.s" name="stateNode" lower="0.0">1.0</parameter>\n')
        W('      <parameter id="rateCG.s" name="stateNode" lower="0.0">1.0</parameter>\n')
        W('      <parameter id="rateGT.s" name="stateNode" lower="0.0">1.0</parameter>\n')
        if tree_prior == "skyline":
            W(f'      <parameter id="bPopSizes.t" dimension="{SKYLINE_GROUPS}" lower="1.0E-3" upper="1.0E9" name="stateNode">4000.0</parameter>\n')
            W(f'      <stateNode id="bGroupSizes.t" spec="beast.base.inference.parameter.IntegerParameter" dimension="{SKYLINE_GROUPS}">23</stateNode>\n')
        else:
            W('      <parameter id="popSize.t" name="stateNode" lower="1.0E-3" upper="1.0E9">8000.0</parameter>\n')
        if clock == "ucld":
            W('      <parameter id="ucldStdev.c" name="stateNode" lower="0.01" upper="10.0">0.3</parameter>\n')
            W(f'      <parameter id="rates.c" name="stateNode" dimension="{n_branches}" lower="1.0E-6" upper="100.0">{init_rates}</parameter>\n')
        W('    </state>\n')

        if init_nwk:
            W(f'    <init id="StartTree.t" spec="beast.base.evolution.tree.TreeParser" '
              f'IsLabelledNewick="true" adjustTipHeights="false" initial="@Tree.t:alignment" '
              f'taxa="@alignment" newick="{init_nwk}"/>\n')
        else:
            W('    <init id="RandomTree.t" spec="RandomTree" estimate="false" initial="@Tree.t:alignment" taxa="@alignment">\n')
            W('      <populationModel id="CP0.t" spec="ConstantPopulation">\n')
            W('        <parameter id="randomPopSize.t" name="popSize">2000.0</parameter>\n')
            W('      </populationModel>\n')
            W('    </init>\n')

        W('    <distribution id="posterior" spec="CompoundDistribution">\n')
        W('      <distribution id="prior" spec="CompoundDistribution">\n')
        if tree_prior == "skyline":
            W('        <distribution id="BayesianSkyline.t" spec="BayesianSkyline" '
              'groupSizes="@bGroupSizes.t" popSizes="@bPopSizes.t">\n')
            W('          <treeIntervals id="BSPTreeIntervals.t" spec="beast.base.evolution.tree.TreeIntervals" '
              'tree="@Tree.t:alignment"/>\n')
            W('        </distribution>\n')
            W('        <distribution id="MarkovChainedPopSizes.t" spec="MarkovChainDistribution" '
              'jeffreys="true" parameter="@bPopSizes.t"/>\n')
        else:
            W('        <distribution id="CoalescentConstant.t" spec="Coalescent">\n')
            W('          <populationModel id="ConstantPopulation.t" spec="ConstantPopulation" popSize="@popSize.t"/>\n')
            W('          <treeIntervals id="TreeIntervals.t" spec="beast.base.evolution.tree.TreeIntervals" '
              'tree="@Tree.t:alignment"/>\n')
            W('        </distribution>\n')
            W('        <distribution id="PopSizePrior.t" spec="beast.base.inference.distribution.Prior" '
              'name="distribution" x="@popSize.t">\n')
            W('          <distr spec="beast.base.inference.distribution.OneOnX"/>\n')
            W('        </distribution>\n')

        W('        <distribution id="ClockPrior.c" spec="beast.base.inference.distribution.Prior" '
          'name="distribution" x="@clockRate.c">\n')
        W('          <distr spec="beast.base.inference.distribution.Uniform" lower="1.0E-10" upper="1.0E-5"/>\n')
        W('        </distribution>\n')

        W('        <distribution id="GammaShapePrior.s" spec="beast.base.inference.distribution.Prior" '
          'name="distribution" x="@gammaShape.s">\n')
        W('          <distr spec="beast.base.inference.distribution.Exponential" mean="1.0"/>\n')
        W('        </distribution>\n')

        W('        <distribution id="FrequenciesPrior.s" spec="beast.base.inference.distribution.Prior" '
          'name="distribution" x="@freqParameter.s">\n')
        W('          <distr spec="beast.base.inference.distribution.Uniform" lower="0.0" upper="1.0"/>\n')
        W('        </distribution>\n')

        for r, beta in (("AC", "10.0"), ("AG", "20.0"), ("AT", "10.0"), ("CG", "10.0"), ("GT", "10.0")):
            W(f'        <distribution id="Rate{r}Prior.s" spec="beast.base.inference.distribution.Prior" '
              f'name="distribution" x="@rate{r}.s">\n')
            W(f'          <distr spec="beast.base.inference.distribution.Gamma" alpha="0.05" beta="{beta}"/>\n')
            W('        </distribution>\n')

        if clock == "ucld":
            W('        <distribution id="RatesPrior.c" spec="beast.base.inference.distribution.Prior" '
              'name="distribution" x="@rates.c">\n')
            W('          <distr id="LogNormalDistributionModel.c" '
              'spec="beast.base.inference.distribution.LogNormalDistributionModel" '
              'S="@ucldStdev.c" M="1.0" meanInRealSpace="true"/>\n')
            W('        </distribution>\n')
            W('        <distribution id="ucldStdevPrior.c" spec="beast.base.inference.distribution.Prior" '
              'name="distribution" x="@ucldStdev.c">\n')
            W('          <distr spec="beast.base.inference.distribution.Exponential" mean="0.3337"/>\n')
            W('        </distribution>\n')

        for n in sorted(taxa):
            lo, hi, _src = dates[n]
            if hi > lo:
                W(f'        <distribution id="tipPrior_{n}" spec="beast.base.evolution.tree.MRCAPrior" '
                  f'tipsonly="true" tree="@Tree.t:alignment">\n')
                W(f'          <taxonset id="tipSet_{n}" spec="TaxonSet"><taxon idref="{n}"/></taxonset>\n')
                W(f'          <distr spec="beast.base.inference.distribution.Uniform" lower="{float(lo):.1f}" upper="{float(hi):.1f}"/>\n')
                W('        </distribution>\n')

        if len(sq_tips) >= 2:
            W('        <distribution id="mrca_modern_uk_squirrel" spec="beast.base.evolution.tree.MRCAPrior" '
              'monophyletic="false" tree="@Tree.t:alignment">\n')
            W('          <taxonset id="set_modern_uk_squirrel" spec="TaxonSet">\n')
            for n in sq_tips:
                W(f'            <taxon idref="{n}"/>\n')
            W('          </taxonset>\n')
            W('        </distribution>\n')

        if len(joint_uk_sq) >= 2:
            W('        <distribution id="mrca_uk_squirrel_and_uk_medieval" spec="beast.base.evolution.tree.MRCAPrior" '
              'monophyletic="false" tree="@Tree.t:alignment">\n')
            W('          <taxonset id="set_uk_squirrel_and_uk_medieval" spec="TaxonSet">\n')
            for n in joint_uk_sq:
                W(f'            <taxon idref="{n}"/>\n')
            W('          </taxonset>\n')
            W('        </distribution>\n')

        W('      </distribution>\n')

        W('      <distribution id="likelihood" spec="CompoundDistribution" useThreads="true">\n')
        W('        <distribution id="treeLikelihood" spec="TreeLikelihood" tree="@Tree.t:alignment">\n')
        W(f'          <data id="filtered" spec="beast.base.evolution.alignment.FilteredAlignment" '
          f'data="@alignment" constantSiteWeights="{weights["A"]} {weights["C"]} '
          f'{weights["G"]} {weights["T"]}" filter="1-"/>\n')
        W('          <siteModel id="SiteModel.s" spec="beast.base.evolution.sitemodel.SiteModel" '
          'gammaCategoryCount="4" shape="@gammaShape.s">\n')
        W('            <substModel id="gtr.s" spec="GTR" rateAC="@rateAC.s" rateAG="@rateAG.s" '
          'rateAT="@rateAT.s" rateCG="@rateCG.s" rateGT="@rateGT.s">\n')
        W('              <frequencies id="estimatedFreqs.s" spec="Frequencies" frequencies="@freqParameter.s"/>\n')
        W('            </substModel>\n')
        W('          </siteModel>\n')
        if clock == "strict":
            W('          <branchRateModel id="StrictClock.c" spec="beast.base.evolution.branchratemodel'
              '.StrictClockModel" clock.rate="@clockRate.c"/>\n')
        else:
            W('          <branchRateModel id="RelaxedClock.c" spec="beast.base.evolution.branchratemodel'
              '.UCRelaxedClockModel" clock.rate="@clockRate.c" rates="@rates.c" '
              'tree="@Tree.t:alignment">\n')
            W('            <distr id="ClockLogNormal.c" '
              'spec="beast.base.inference.distribution.LogNormalDistributionModel" '
              'S="@ucldStdev.c" M="1.0" meanInRealSpace="true"/>\n')
            W('          </branchRateModel>\n')
        W('        </distribution>\n')
        W('      </distribution>\n')
        W('    </distribution>\n')

        pop_ref = "bPopSizes.t" if tree_prior == "skyline" else "popSize.t"
        for op in (
            '<operator id="bicepsEpochTop" spec="beast.base.evolution.operator.EpochFlexOperator" tree="@Tree.t:alignment" scaleFactor="0.1" weight="4.0"/>',
            '<operator id="bicepsEpochAll" spec="beast.base.evolution.operator.EpochFlexOperator" tree="@Tree.t:alignment" fromOldestTipOnly="false" scaleFactor="0.1" weight="4.0"/>',
            '<operator id="treeStretchClock" spec="beast.base.evolution.operator.TreeStretchOperator" tree="@Tree.t:alignment" meanRate="@clockRate.c" scaleFactor="0.05" weight="18.0"/>',
            '<operator id="treeRootScaler" spec="beast.base.evolution.operator.kernel.BactrianScaleOperator" rootOnly="true" scaleFactor="0.1" tree="@Tree.t:alignment" weight="3.0"/>',
            '<operator id="uniformOp" spec="beast.base.evolution.operator.kernel.BactrianNodeOperator" tree="@Tree.t:alignment" weight="25.0"/>',
            '<operator id="subtreeSlide" spec="beast.base.evolution.operator.kernel.BactrianSubtreeSlide" size="50.0" tree="@Tree.t:alignment" weight="15.0"/>',
            '<operator id="narrow" spec="Exchange" tree="@Tree.t:alignment" weight="15.0"/>',
            '<operator id="wide" spec="Exchange" isNarrow="false" tree="@Tree.t:alignment" weight="3.0"/>',
            '<operator id="wilsonBalding" spec="WilsonBalding" tree="@Tree.t:alignment" weight="3.0"/>',
            '<operator id="clockScaler" spec="beast.base.evolution.operator.kernel.BactrianScaleOperator" parameter="@clockRate.c" scaleFactor="0.05" weight="5.0"/>',
            f'<operator id="upDownClockTreePop" spec="beast.base.inference.operator.kernel.BactrianUpDownOperator" scaleFactor="0.05" weight="18.0"><up idref="clockRate.c"/><down idref="Tree.t:alignment"/><down idref="{pop_ref}"/></operator>',
            '<operator id="gammaShapeScaler" spec="beast.base.evolution.operator.kernel.BactrianScaleOperator" parameter="@gammaShape.s" scaleFactor="0.5" weight="0.5"/>',
            '<operator id="freqExchanger" spec="beast.base.inference.operator.kernel.BactrianDeltaExchangeOperator" delta="0.01" parameter="@freqParameter.s" weight="0.2"/>',
        ):
            W(f'    {op}\n')

        if tree_prior == "skyline":
            W('    <operator id="popSizesScaler" spec="beast.base.evolution.operator.kernel.BactrianScaleOperator" parameter="@bPopSizes.t" scaleFactor="0.2" weight="15.0"/>\n')
            W('    <operator id="groupSizesDelta" spec="beast.base.inference.operator.kernel.BactrianDeltaExchangeOperator" delta="1" integer="true" weight="6.0" intparameter="@bGroupSizes.t"/>\n')
        else:
            W('    <operator id="popSizeScaler" spec="beast.base.evolution.operator.kernel.BactrianScaleOperator" parameter="@popSize.t" scaleFactor="0.2" weight="5.0"/>\n')

        for r in ("AC", "AG", "AT", "CG", "GT"):
            W(f'    <operator id="rate{r}Scaler" spec="beast.base.evolution.operator.kernel.BactrianScaleOperator" '
              f'parameter="@rate{r}.s" scaleFactor="0.2" weight="0.2"/>\n')

        if clock == "ucld":
            W('    <operator id="upDownClockRates" spec="beast.base.inference.operator.kernel.BactrianUpDownOperator" '
              'scaleFactor="0.05" weight="15.0"><up idref="clockRate.c"/><down idref="rates.c"/></operator>\n')
            W('    <operator id="ORCAdaptableSigma" spec="beast.base.evolution.operator.AdaptableOperatorSampler" weight="6.0">\n')
            W('      <parameter idref="ucldStdev.c"/>\n')
            W('      <operator id="ORCucldStdevScaler" spec="orc.consoperators.UcldScalerOperator" '
              'distr="@LogNormalDistributionModel.c" rates="@rates.c" scaleFactor="0.3" stdev="@ucldStdev.c" weight="1.0">\n')
            W('        <kernel spec="beast.base.inference.operator.kernel.KernelDistribution$Bactrian" m="0.95" mode="bactrian_normal"/>\n')
            W('      </operator>\n')
            W('      <operator id="ORCUcldStdevRW" spec="beast.base.inference.operator.kernel.BactrianRandomWalkOperator" '
              'parameter="@ucldStdev.c" scaleFactor="0.1" weight="1.0"/>\n')
            W('      <operator id="ORCUcldStdevScale" spec="beast.base.evolution.operator.kernel.BactrianScaleOperator" '
              'parameter="@ucldStdev.c" scaleFactor="0.3" weight="1.0"/>\n')
            W('      <operator id="ORCSamplePriorSigma" spec="orc.operators.SampleFromPriorOperator" '
              'parameter="@ucldStdev.c" prior2="@ucldStdevPrior.c" weight="1.0"/>\n')
            W('    </operator>\n')
            W('    <operator id="ORCAdaptableRoot" spec="beast.base.evolution.operator.AdaptableOperatorSampler" '
              'parameter="@rates.c" tree="@Tree.t:alignment" weight="3.0">\n')
            W('      <operator id="ORCRootSimpleDist" spec="orc.consoperators.SimpleDistance" '
              'clockModel="@RelaxedClock.c" rates="@rates.c" tree="@Tree.t:alignment" twindowSize="50.0" weight="1.0">\n')
            W('        <kernel spec="beast.base.inference.operator.kernel.KernelDistribution$Bactrian" m="0.95" mode="bactrian_normal"/>\n')
            W('      </operator>\n')
            W('      <operator id="ORCRootSmallPulley" spec="orc.consoperators.SmallPulley" '
              'clockModel="@RelaxedClock.c" dwindowSize="0.0001" rates="@rates.c" tree="@Tree.t:alignment" weight="1.0">\n')
            W('        <kernel spec="beast.base.inference.operator.kernel.KernelDistribution$Bactrian" m="0.95" mode="bactrian_normal"/>\n')
            W('      </operator>\n')
            W('    </operator>\n')
            W('    <operator id="ORCAdaptableInternal" spec="beast.base.evolution.operator.AdaptableOperatorSampler" '
              'parameter="@rates.c" tree="@Tree.t:alignment" weight="30.0">\n')
            W('      <operator id="ORCInConstantDist" spec="orc.consoperators.InConstantDistanceOperator" '
              'clockModel="@RelaxedClock.c" rates="@rates.c" tree="@Tree.t:alignment" twindowSize="50.0" weight="1.0">\n')
            W('        <kernel spec="beast.base.inference.operator.kernel.KernelDistribution$Bactrian" m="0.95" mode="bactrian_normal"/>\n')
            W('      </operator>\n')
            W('      <operator id="ORCRatesRW" spec="beast.base.inference.operator.kernel.BactrianRandomWalkOperator" '
              'parameter="@rates.c" scaleFactor="0.1" weight="1.0"/>\n')
            W('      <operator id="ORCRatesScale" spec="beast.base.evolution.operator.kernel.BactrianScaleOperator" '
              'parameter="@rates.c" scaleFactor="0.3" weight="1.0"/>\n')
            W('      <operator id="ORCSamplePriorRates" spec="orc.operators.SampleFromPriorOperator" '
              'np="1" parameter="@rates.c" prior2="@RatesPrior.c" weight="1.0"/>\n')
            W('    </operator>\n')
            W('    <operator id="ORCAdaptableNER" spec="beast.base.evolution.operator.AdaptableOperatorSampler" '
              'tree="@Tree.t:alignment" weight="15.0">\n')
            W('      <metric spec="beastlabs.evolution.tree.RNNIMetric" taxonset="@TaxonSet.alignment"/>\n')
            W('      <operator id="ORCNER_null" spec="orc.operators.MetaNEROperator" rates="@rates.c" tree="@Tree.t:alignment" weight="1.0"/>\n')
            W('      <operator id="ORCNER_dAE_dBE_dCE" spec="orc.ner.NEROperator_dAE_dBE_dCE" rates="@rates.c" tree="@Tree.t:alignment" weight="1.0"/>\n')
            W('    </operator>\n')

        for n in sorted(taxa):
            lo, hi, _src = dates[n]
            if hi > lo:
                win = max(1.0, round((hi - lo) / 4.0, 1))
                W(f'    <operator id="tipDate_{n}" spec="TipDatesRandomWalker" windowSize="{win}" '
                  f'tree="@Tree.t:alignment" taxonset="@tipSet_{n}" weight="1.0"/>\n')

        W(f'    <logger id="tracelog" fileName="{base}.log" logEvery="{sample_every}" model="@posterior">\n')
        for ref in ("posterior", "likelihood", "prior", "treeLikelihood", "clockRate.c", "gammaShape.s"):
            W(f'      <log idref="{ref}"/>\n')
        if tree_prior == "skyline":
            W('      <log idref="BayesianSkyline.t"/>\n')
            W('      <log idref="bPopSizes.t"/>\n')
        else:
            W('      <log idref="popSize.t"/>\n')
        if clock == "ucld":
            W('      <log idref="ucldStdev.c"/>\n')
            W('      <log id="rateStat.c" spec="beast.base.evolution.RateStatistic" '
              'branchratemodel="@RelaxedClock.c" tree="@Tree.t:alignment"/>\n')
        if len(sq_tips) >= 2:
            W('      <log idref="mrca_modern_uk_squirrel"/>\n')
        if len(joint_uk_sq) >= 2:
            W('      <log idref="mrca_uk_squirrel_and_uk_medieval"/>\n')
        for n in sorted(taxa):
            if dates[n][1] > dates[n][0]:
                W(f'      <log idref="tipPrior_{n}"/>\n')
        W('      <log id="treeHeight" spec="beast.base.evolution.tree.TreeStatLogger" tree="@Tree.t:alignment"/>\n')
        W('    </logger>\n')

        clock_ref = '@StrictClock.c' if clock == 'strict' else '@RelaxedClock.c'
        W(f'    <logger id="treelog" fileName="{base}.trees" logEvery="{sample_every}" mode="tree">\n')
        W(f'      <log id="treeLogger" spec="beast.base.evolution.TreeWithMetaDataLogger" '
          f'branchratemodel="{clock_ref}" tree="@Tree.t:alignment"/>\n')
        W('    </logger>\n')
        W(f'    <logger id="screenlog" logEvery="{sample_every * 10}"><log idref="posterior"/><log idref="clockRate.c"/></logger>\n')
        W('  </run>\n</beast>\n')

    root = ET.parse(path).getroot()
    seen_ids = set()
    for el in root.iter():
        eid = el.attrib.get("id")
        if eid:
            if eid in seen_ids:
                cfg.die(f"duplicate XML id '{eid}' generated in {path}")
            seen_ids.add(eid)

def require_validated():
    p = f"{cfg.DIRS['results']}/01_validation.json"
    if not os.path.exists(p):
        cfg.die("run 01_metadata.py first")
    v = json.load(open(p))
    if not v.get("passed"):
        cfg.die("01_metadata.py reports unresolved blockers:\n  - " + "\n  - ".join(v["blockers"]))

def main():
    cfg.mkdirs()
    require_validated()
    m = json.load(open(cfg.need(f"{cfg.DIRS['results']}/06_matrix.json", "matrix summary")))
    rows = list(csv.DictReader(open(cfg.need(f"{cfg.DIRS['metadata']}/cohorts.tsv", "cohorts")),
                               delimiter="\t"))
    drop = {r["individual"] for r in rows if r["cohort"] == "outgroup_lepromatosis"}
    dates, cohort_of = {}, {}
    for r in rows:
        ind = r["individual"]
        cohort_of[ind] = r["cohort"]
        if ind in drop or ind in dates:
            continue
        if not r["date_min"] or not r["date_max"]:
            cfg.die(f"{ind} has no date range")
        dates[ind] = (int(r["date_min"]), int(r["date_max"]), r["date_source"])

    bp = m["beast_primary"]
    taxa = read_fasta(cfg.resolve_path(bp["alignment"], "matrix"))
    if set(taxa) & drop:
        cfg.die("outgroup taxa leaked into beast_leprae.fasta")
    missing = sorted(set(taxa) - set(dates))
    if missing:
        cfg.die(f"alignment taxa with no date: {', '.join(missing)}")

    rooted_main = f"{cfg.DIRS['tree']}/leprae_ml.rooted.nwk"
    rooted_low = f"{cfg.DIRS['tree']}/leprae_ml_with_lowcov.rooted.nwk"

    out = {}
    specs = [
        ("strict", "strict", "constant"),
        ("ucld", "ucld", "constant"),
        ("ucld_skyline", "ucld", "skyline"),
    ]
    for name, clk, tp in specs:
        p = f"{cfg.DIRS['beast']}/leprae_{name}.xml"
        write_beast_xml(p, taxa, dates, cohort_of, bp["constant_site_weights"],
                        clock=clk, tree_prior=tp, rooted_nwk=rooted_main)
        out[name] = p

    bnx = m.get("beast_no_crossmap_tips", {})
    if bnx.get("enabled") and bnx.get("alignment"):
        taxa_nx = read_fasta(cfg.resolve_path(bnx["alignment"], "matrix"))
        for clk in ("strict", "ucld"):
            p_nx = f"{cfg.DIRS['beast']}/leprae_no_crossmap_{clk}.xml"
            write_beast_xml(p_nx, taxa_nx, dates, cohort_of, bnx["constant_site_weights"],
                            clock=clk, tree_prior="constant", rooted_nwk=rooted_main)
            out[f"no_crossmap_{clk}"] = p_nx

    bw = m.get("beast_with_lowcov", {})
    if bw.get("enabled") and bw.get("alignment"):
        taxa_low = read_fasta(cfg.resolve_path(bw["alignment"], "matrix"))
        p_low = f"{cfg.DIRS['beast']}/leprae_with_lowcov_ucld.xml"
        write_beast_xml(p_low, taxa_low, dates, cohort_of, bw["constant_site_weights"],
                        clock="ucld", tree_prior="constant", rooted_nwk=rooted_low)
        out["ucld_with_lowcov"] = p_low

    cfg.write_json("08_beast.json", {
        "xml": out,
        "replicate_chains_per_primary_clock": REPLICATE_CHAINS,
        "chain_length_steps": STRICT_CHAIN,
        "skyline_chain_length_steps": SKYLINE_CHAIN,
        "sample_every_steps": STRICT_SAMPLE,
        "taxa_primary": len(taxa),
        "taxa_no_crossmap_sensitivity": bnx.get("taxa", 0),
        "outgroup_excluded": sorted(drop),
        "constant_site_weights": bp["constant_site_weights"],
        "tip_date_ranges_sampled": {
            n: [dates[n][0], dates[n][1]] for n in sorted(taxa) if dates[n][1] > dates[n][0]
        },
    })

if __name__ == "__main__":
    main()
