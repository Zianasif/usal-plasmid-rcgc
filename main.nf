#!/usr/bin/env nextflow
// USAL plasmid rCGC pipeline. The stages and the reasoning are in docs/PIPELINE.md;
// run it with scripts/nf.sh. Every step runs a script in scripts/, the same one that runs
// by hand (paths come from scripts/usal_paths.py), so the tables are the ones the docs
// describe. Each step gets its scripts as inputs, so editing one re-runs what it feeds.
//
//   0  inputs     verify FASTAs; master table (File S1+S2, PTU); map 2023 BGCs to accessions
//   1  run 1      rhizoSMASH on each FASTA (Prodigal); counts; the order models; profiles
//   2  annotate   Prokka -> rhizoSMASH run 2 on its gene calls; checks vs 2023 and run 1
//   3  validate   KofamScan on rCGC-region proteins           (needs the KOfam database)
//   4  mobility   MOB-suite mob_typer per plasmid             (needs the MOB-suite database)
//   +  BiG-SCAPE  feasibility test on ~100 rCGC regions       (--bigscape true)

include { VERIFY_FASTA; BUILD_MASTER; MERGE_PTU; RECOVER_BGC } from './modules/inputs'
include { RHIZOSMASH as RHIZO_RUN1; RHIZOSMASH as RHIZO_RUN2 } from './modules/rhizosmash'
include { PROKKA } from './modules/prokka'
include { VALIDATE_RUN1; COUNT_RUN1; RUN1_REPORTS; ORDER_MODELS; SUBSTRATE_PROFILES;
          CHECK_VS_2023; COMPARE_RUNS } from './modules/analysis'
include { KOFAM_PREPARE as KOFAM_PREPARE_RUN1; KOFAM_PREPARE as KOFAM_PREPARE_RUN2 } from './modules/analysis'
include { KOFAMSCAN; MOBSUITE; SELECT_BIGSCAPE; BIGSCAPE } from './modules/optional'

// Prokka writes these into GenBank source fields: keep them to safe characters.
// (Same rule as scripts/run_prokka.py, so adopted and new outputs agree.)
def clean(s, fallback) {
    def t = (s ?: '').trim().replaceAll(/[^A-Za-z0-9._()\-]/, '_')
    return t ?: fallback
}

// The scripts a step runs, plus the shared paths module, staged as inputs: Nextflow
// re-runs a step whenever one of its scripts changes, instead of reusing a stale result.
def code(names) {
    return (names + ['usal_paths.py']).collect { n -> file("${projectDir}/scripts/${n}", checkIfExists: true) }
}

// One plasmid's settings, from its row of plasmid_master_table_ptu.csv.
def plasmidMeta(row) {
    def code4 = ['Mycoplasmatales', 'Entomoplasmatales']     // TGA = Trp
    def parts = (row.species ?: '').split(' ', 2)
    return [
        id      : row.accession,
        size    : row.size_bp as long,
        locustag: row.accession.split(/\./)[0].replaceAll(/[^A-Za-z0-9]/, ''),
        kingdom : row.superkingdom == 'Archaea' ? 'Archaea' : 'Bacteria',
        gcode   : row.order in code4 ? 4 : 11,
        genus   : clean(row.genus, 'Unknown'),
        species : clean(parts.size() > 1 ? parts[1] : 'sp.', 'sp.'),
        plasmid : clean(row.plasmid_name, 'unnamed'),
    ]
}

workflow {
    fasta_dir = file(params.fasta_dir, checkIfExists: true)
    bgc_zip   = file(params.bgc_zip, checkIfExists: true)

    // ---- 0. inputs --------------------------------------------------------------------
    VERIFY_FASTA(fasta_dir, file(params.file_s1, checkIfExists: true), code(['verify_fasta.py']))
    BUILD_MASTER(file(params.file_s1, checkIfExists: true), file(params.file_s2, checkIfExists: true),
                 code(['build_master_table.py']))
    MERGE_PTU(BUILD_MASTER.out.master, file(params.rs_xlsx, checkIfExists: true), code(['merge_ptu.py']))
    master_ptu = MERGE_PTU.out.master_ptu
    RECOVER_BGC(fasta_dir, bgc_zip, master_ptu, code(['recover_bgc_accessions.py']))

    // every plasmid, largest first, released only once the FASTA check has passed
    plasmids = master_ptu
        .combine(VERIFY_FASTA.out)
        .map { csv, _log -> csv }
        .splitCsv(header: true, quote: '"')
        .map { row -> plasmidMeta(row) }
        .toSortedList { a, b -> b.size <=> a.size }
        .flatMap { metas ->
            def tags = metas.collect { m -> m.locustag }
            if (tags.size() != tags.toSet().size()) error('locus tag collision')
            metas
        }
    with_fasta = plasmids.map { m -> tuple(m, file("${params.fasta_dir}/${m.id}.fasta", checkIfExists: true)) }

    // ---- 1. rhizoSMASH run 1 and its analyses ---------------------------------------------
    RHIZO_RUN1(with_fasta.map { m, fa -> tuple(m.id, fa) })
    rhizo1 = RHIZO_RUN1.out.dir.map { _acc, d -> d }.collect()
    VALIDATE_RUN1(rhizo1, master_ptu, code(['validate.py']))
    COUNT_RUN1(rhizo1, master_ptu, code(['analyse.py']))
    counts = COUNT_RUN1.out.counts
    if (params.analysis) {
        RUN1_REPORTS(counts, code(['analyse2.py', 'analyse3.py', 'analyse4.py']))
        ORDER_MODELS(counts, code(['order_models_clustered.py']))
        SUBSTRATE_PROFILES(rhizo1, counts, code(['substrate_profiles.py']))
        KOFAM_PREPARE_RUN1('run1', rhizo1, code(['kofam_prepare.py']))
    }

    // ---- 2-4. annotation chain: --only / --limit restrict it ------------------------------
    only  = params.only ? params.only.toString().tokenize(',')*.trim().toSet() : null
    chain = with_fasta.filter { m, _fa -> only == null || m.id in only }
    if (params.limit) {
        chain = chain.take(params.limit as int)
    }

    if (params.annotate) {
        PROKKA(chain, code(['check_prokka_gbk.py']))
        prokka_ok = PROKKA.out.dir.filter { _m, d -> d.resolve('.ok').exists() }
        RHIZO_RUN2(prokka_ok.map { m, d -> tuple(m.id, d.resolve("${m.id}.gbk")) })
        rhizo2 = RHIZO_RUN2.out.dir.map { _acc, d -> d }.collect()

        CHECK_VS_2023(prokka_ok.map { _m, d -> d }.collect(), RECOVER_BGC.out.regions, bgc_zip,
                      code(['check_prokka_vs_2023.py']))
        COMPARE_RUNS(rhizo1, rhizo2, counts, code(['compare_runs.py']))
        KOFAM_PREPARE_RUN2('run2', rhizo2, code(['kofam_prepare.py']))

        if (params.kofam_profiles && params.kofam_ko_list) {
            KOFAMSCAN(KOFAM_PREPARE_RUN2.out.faa,
                      file(params.kofam_profiles, checkIfExists: true),
                      file(params.kofam_ko_list, checkIfExists: true))
        }
    }

    if (params.mobsuite_db) {
        MOBSUITE(chain.map { m, fa -> tuple(m.id, fa) }, file(params.mobsuite_db, checkIfExists: true))
    }

    if (params.bigscape) {
        SELECT_BIGSCAPE(rhizo1, code(['select_bigscape_subset.py']))
        BIGSCAPE(SELECT_BIGSCAPE.out.gbks, file(params.pfam_dir, checkIfExists: true))
    }
}
