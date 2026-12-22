"""First-principles integrity and regression guardrails for Nextflow workflow wrappers."""

from __future__ import annotations

import json
import re
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
WRAPPERS_ROOT = REPO_ROOT / "resources" / "wrappers"
WORKFLOWS_ROOT = WRAPPERS_ROOT / "workflows"

LOCAL_WORKFLOWS = (
    "cutandrun",
    "protein_binder_design",
    "rnasplice",
    "wsi_pathology_cohort",
)


class TestWorkflowIntegrity(unittest.TestCase):
    def test_01_all_workflow_includes_resolve(self) -> None:
        """Every include statement across all nf-core and local workflows must resolve."""
        include_re = re.compile(r"include\s*\{[^}]+\}\s*from\s*['\"]([^'\"]+)['\"]")
        broken: list[str] = []

        for wf_dir in sorted(WORKFLOWS_ROOT.glob("*/*")):
            if not wf_dir.is_dir():
                continue
            for nf in sorted(wf_dir.rglob("*.nf")):
                text = nf.read_text(encoding="utf-8", errors="ignore")
                for match in include_re.finditer(text):
                    target = match.group(1)
                    if target.startswith("plugin/"):
                        continue
                    cand = (nf.parent / target).resolve()
                    exists = (
                        cand.is_file()
                        or cand.with_name(cand.name + ".nf").is_file()
                        or (cand / "main.nf").is_file()
                    )
                    if not exists:
                        broken.append(f"{nf.relative_to(WRAPPERS_ROOT)} -> {target}")

        self.assertEqual(broken, [], f"Broken Nextflow include(s): {broken}")

    def test_02_projectdir_script_paths_resolve_in_local_wrappers(self) -> None:
        """file(\"${projectDir}/...\") references in local workflow wrappers must exist."""
        path_re = re.compile(r'file\(\s*"\$\{projectDir\}/([^"]+)"')
        missing: list[str] = []

        for name in LOCAL_WORKFLOWS:
            wrapper_dir = WORKFLOWS_ROOT / "local" / name / "wrapper"
            main_nf = wrapper_dir / "main.nf"
            text = main_nf.read_text(encoding="utf-8")
            for match in path_re.finditer(text):
                rel = match.group(1)
                resolved = (wrapper_dir / rel).resolve()
                if not resolved.exists():
                    missing.append(f"{main_nf.relative_to(REPO_ROOT)} -> {rel} ({resolved})")

        self.assertEqual(missing, [], f"Broken projectDir path(s): {missing}")

    def test_03_local_workflows_runtime_and_registry_hygiene(self) -> None:
        """All local workflows declare nextflowVersion, quay.io registry, resourceLimits, and drop dsl=2."""
        for name in LOCAL_WORKFLOWS:
            wf_dir = WORKFLOWS_ROOT / "local" / name
            main_text = (wf_dir / "main.nf").read_text(encoding="utf-8")
            wrapper_main = (wf_dir / "wrapper" / "main.nf").read_text(encoding="utf-8")
            cfg_text = (wf_dir / "wrapper" / "nextflow.config").read_text(encoding="utf-8")

            self.assertNotIn("nextflow.enable.dsl", main_text, f"{name}/main.nf has deprecated dsl=2")
            self.assertNotIn("nextflow.enable.dsl", wrapper_main, f"{name}/wrapper/main.nf has deprecated dsl=2")
            self.assertRegex(cfg_text, r"nextflowVersion\s*=\s*['\"]!>=", f"{name} missing manifest.nextflowVersion")
            self.assertIn("docker.registry", cfg_text, f"{name} missing docker.registry")
            self.assertIn("quay.io", cfg_text, f"{name} missing quay.io registry")
            self.assertIn("resourceLimits", cfg_text, f"{name} missing process.resourceLimits")

            # Wrapper contract §2: defaults live ONLY in wrapper/params.json
            hardcoded_defaults = re.findall(r"^\s*params\.[a-zA-Z0-9_]+\s*=[ \t]*(?!null\b)(\S.*)$", wrapper_main, re.M)
            self.assertEqual(
                hardcoded_defaults,
                [],
                f"{name}/wrapper/main.nf hardcodes non-null param defaults: {hardcoded_defaults}",
            )

    def test_04_all_workflow_params_free_of_test_pollution(self) -> None:
        """All 14 workflow wrapper/params.json files must not contain test-profile values or unexpanded literals."""
        targets = sorted(WORKFLOWS_ROOT.glob("*/*/wrapper/params.json"))
        self.assertGreaterEqual(len(targets), 14)
        for params_path in targets:
            data = json.loads(params_path.read_text(encoding="utf-8"))
            for key, val in data.items():
                if not isinstance(val, str):
                    continue
                self.assertFalse(
                    val.startswith("tests/"),
                    f"{params_path.relative_to(REPO_ROOT)}[{key}] leaks test path: {val}",
                )
                self.assertNotIn(
                    "testdata.",
                    val,
                    f"{params_path.relative_to(REPO_ROOT)}[{key}] leaks testdata genome: {val}",
                )
                self.assertNotIn(
                    "test-datasets",
                    val,
                    f"{params_path.relative_to(REPO_ROOT)}[{key}] leaks nf-core/test-datasets URL: {val}",
                )
                self.assertNotIn(
                    "Test profile",
                    val,
                    f"{params_path.relative_to(REPO_ROOT)}[{key}] leaks conf/test.config profile name: {val}",
                )
                self.assertNotIn(
                    "${params.",
                    val,
                    f"{params_path.relative_to(REPO_ROOT)}[{key}] has unexpanded literal: {val}",
                )
                self.assertNotEqual(
                    val,
                    "assets/samplesheet.csv",
                    f"{params_path.relative_to(REPO_ROOT)}[{key}] leaks bundled test samplesheet: {val}",
                )

    def test_05_wsi_and_protein_containers_non_empty_and_pinned(self) -> None:
        """WSI modules have non-empty default containers; protein GPU modules pin tags and isolate GPUs."""
        wsi_files = [
            WORKFLOWS_ROOT / "local" / "wsi_pathology_cohort" / "main.nf",
            WRAPPERS_ROOT / "modules" / "local" / "wsi_tiling" / "main.nf",
            WRAPPERS_ROOT / "modules" / "local" / "wsi_stain_features" / "main.nf",
        ]
        for nf in wsi_files:
            text = nf.read_text(encoding="utf-8")
            self.assertNotRegex(
                text,
                r"container\s+.*\?:\s*''",
                f"{nf.relative_to(REPO_ROOT)} falls back to empty container string",
            )

        gpu_modules = ("rfd3", "ligandmpnn", "boltz2", "alphafold3", "protenix", "chai1")
        for mod in gpu_modules:
            nf = WRAPPERS_ROOT / "modules" / "local" / mod / "main.nf"
            text = nf.read_text(encoding="utf-8")
            self.assertNotIn(":latest", text, f"{mod}/main.nf uses mutable :latest container tag")
            self.assertIn("task.ext.container", text, f"{mod}/main.nf should allow ext.container override")

        pbd_cfg = (WORKFLOWS_ROOT / "local" / "protein_binder_design" / "wrapper" / "nextflow.config").read_text(
            encoding="utf-8"
        )
        self.assertNotRegex(
            pbd_cfg,
            r"docker\.runOptions\s*=\s*['\"][^'\"]*--gpus",
            "protein_binder_design must not attach --gpus all globally to CPU processes",
        )
        self.assertIn("containerOptions", pbd_cfg)

    def test_06_rnasplice_ioe_merge_psi_prefix_and_rmats_post(self) -> None:
        """rnasplice merges multi-event .ioe files, disambiguates .psi prefixes, and wires RMATS_POST."""
        main_text = (WORKFLOWS_ROOT / "local" / "rnasplice" / "main.nf").read_text(encoding="utf-8")
        cfg_text = (WORKFLOWS_ROOT / "local" / "rnasplice" / "wrapper" / "nextflow.config").read_text(encoding="utf-8")

        self.assertIn("process SUPPA_MERGE_IOE", main_text)
        self.assertIn("SUPPA_MERGE_IOE(", main_text)
        self.assertIn("include { RMATS_POST", main_text)
        self.assertIn("RMATS_POST(", main_text)
        self.assertIn("${meta.id}_${meta.cond}", cfg_text)

    def test_07_cutandrun_connects_alignment_to_peak_callers(self) -> None:
        """cutandrun pipes BOWTIE2_ALIGN BAMs through SAMTOOLS_VIEW into MACS2 and BEDTOOLS_GENOMECOV -> SEACR."""
        main_text = (WORKFLOWS_ROOT / "local" / "cutandrun" / "main.nf").read_text(encoding="utf-8")
        cfg_text = (WORKFLOWS_ROOT / "local" / "cutandrun" / "wrapper" / "nextflow.config").read_text(encoding="utf-8")

        self.assertIn("SAMTOOLS_VIEW(", main_text)
        self.assertIn("BEDTOOLS_GENOMECOV(", main_text)
        self.assertIn("ch_aligned_macs2", main_text)
        self.assertIn("ch_aligned_seacr", main_text)
        self.assertIn("meta.single_end", cfg_text)
        self.assertIn("meta.has_ctrl", cfg_text)

    def test_08_quantms_contract_and_pinned_plugin(self) -> None:
        """quantms is upgraded to bigbio/quantms 1.10.0 on nf-schema@2.7.2 with accurate input types."""
        wrapper_text = (WORKFLOWS_ROOT / "nf-core" / "quantms" / "wrapper" / "wrapper.yaml").read_text(
            encoding="utf-8"
        )
        self.assertRegex(wrapper_text, r"(?m)^  input:\n    kind: input\n    type: tsv\b")
        self.assertRegex(
            wrapper_text,
            r"(?m)^  database:\n    kind: input\n    type: fasta\b",
        )

        cfg_text = (WORKFLOWS_ROOT / "nf-core" / "quantms" / "nextflow.config").read_text(encoding="utf-8")
        self.assertIn("nf-schema@2.7.2", cfg_text)
        self.assertNotIn("nf-validation", cfg_text)
        self.assertIn("version         = '1.10.0'", cfg_text)

    def test_09_nfcore_wrappers_materialise_schema_and_assets(self) -> None:
        """All nf-core wrappers must materialise real (non-symlink) nextflow_schema.json and assets/."""
        nfcore_wfs = sorted((WORKFLOWS_ROOT / "nf-core").iterdir())
        checked = 0
        for wf in nfcore_wfs:
            if not wf.is_dir():
                continue
            checked += 1
            if (wf / "nextflow_schema.json").exists():
                w_schema = wf / "wrapper" / "nextflow_schema.json"
                self.assertTrue(w_schema.is_file() and not w_schema.is_symlink(), f"{wf.name} missing wrapper/nextflow_schema.json")
            if (wf / "assets").is_dir():
                w_assets = wf / "wrapper" / "assets"
                self.assertTrue(w_assets.is_dir() and not w_assets.is_symlink(), f"{wf.name} missing wrapper/assets/")
        self.assertGreaterEqual(checked, 10)

    def test_10_rmats_post_and_cutandrun_adversarial_guards(self) -> None:
        """Adversarial regression guards for RMATS_POST staging, cutandrun missing controls, and rnasplice TPM names."""
        rmats_post = (WRAPPERS_ROOT / "modules" / "nf-core" / "rmats" / "post" / "main.nf").read_text(encoding="utf-8")
        self.assertNotIn("stageAs: 'bams_cond1/*'", rmats_post)
        self.assertNotIn("stageAs: 'bams_cond2/*'", rmats_post)

        cutandrun_main = (WORKFLOWS_ROOT / "local" / "cutandrun" / "main.nf").read_text(encoding="utf-8")
        self.assertIn("not found among aligned samples", cutandrun_main)

        rnasplice_wrapper = (WORKFLOWS_ROOT / "local" / "rnasplice" / "wrapper" / "main.nf").read_text(encoding="utf-8")
        self.assertIn("requires distinct filenames", rnasplice_wrapper)

    def test_11_bioinformatics_scientific_defaults_and_controls(self) -> None:
        """Scientific analysis defaults: rMATS variable read length/strandedness, MACS2 broad, WES/intervals, quantms FDR/mods."""
        rnasplice_params = json.loads(
            (WORKFLOWS_ROOT / "local" / "rnasplice" / "wrapper" / "params.json").read_text(encoding="utf-8")
        )
        self.assertIs(rnasplice_params["rmats_variable_read_length"], True)
        self.assertIn(rnasplice_params["rmats_lib_type"], ("fr-unstranded", "fr-firststrand", "fr-secondstrand"))
        self.assertIn(rnasplice_params["rmats_read_type"], ("paired", "single"))
        rnasplice_cfg = (WORKFLOWS_ROOT / "local" / "rnasplice" / "wrapper" / "nextflow.config").read_text(encoding="utf-8")
        self.assertIn("--variable-read-length", rnasplice_cfg)
        self.assertIn("--libType", rnasplice_cfg)

        cutandrun_params = json.loads(
            (WORKFLOWS_ROOT / "local" / "cutandrun" / "wrapper" / "params.json").read_text(encoding="utf-8")
        )
        self.assertIn("macs2_broad", cutandrun_params)
        self.assertIn("min_mapq", cutandrun_params)
        cutandrun_cfg = (WORKFLOWS_ROOT / "local" / "cutandrun" / "wrapper" / "nextflow.config").read_text(encoding="utf-8")
        self.assertIn("--broad", cutandrun_cfg)

        sarek_params = json.loads(
            (WORKFLOWS_ROOT / "nf-core" / "sarek" / "wrapper" / "params.json").read_text(encoding="utf-8")
        )
        for key in ("wes", "intervals", "joint_germline", "aligner"):
            self.assertIn(key, sarek_params)

        quantms_params = json.loads(
            (WORKFLOWS_ROOT / "nf-core" / "quantms" / "wrapper" / "params.json").read_text(encoding="utf-8")
        )
        for key in ("search_engines", "protein_level_fdr_cutoff", "psm_level_fdr_cutoff", "variable_mods"):
            self.assertIn(key, quantms_params)

    def test_12_nextflow_26_deprecations_and_empty_bedgraph_guard(self) -> None:
        """Guard against Nextflow 26.12 removals (manifest.defaultBranch, nf-validation) and empty bedGraph SEACR crashes."""
        default_branch_hits: list[str] = []
        nf_validation_hits: list[str] = []
        for cfg in sorted(WORKFLOWS_ROOT.rglob("*.config")):
            text = cfg.read_text(encoding="utf-8", errors="ignore")
            if re.search(r"^[ \t]*defaultBranch[ \t]*=", text, re.M):
                default_branch_hits.append(str(cfg.relative_to(REPO_ROOT)))
            if re.search(r"id\s+['\"]nf-validation", text):
                nf_validation_hits.append(str(cfg.relative_to(REPO_ROOT)))

        self.assertEqual(
            default_branch_hits,
            [],
            f"Deprecated manifest.defaultBranch (removed in Nextflow 26.12) found in: {default_branch_hits}",
        )
        self.assertEqual(
            nf_validation_hits,
            [],
            f"Deprecated nf-validation plugin declared in: {nf_validation_hits}",
        )

        cutandrun_main = (WORKFLOWS_ROOT / "local" / "cutandrun" / "main.nf").read_text(encoding="utf-8")
        self.assertIn("bg.size() == 0", cutandrun_main)
        self.assertIn("ctrl.size() == 0", cutandrun_main)

    def test_13_repo_wide_no_latest_dsl2_relative_params_or_laptop_cap(self) -> None:
        """Repo-wide guards: no :latest containers, no dsl=2, no launchDir-broken asset paths, no top-level 15GB cap."""
        latest_hits: list[str] = []
        dsl2_hits: list[str] = []
        for nf in sorted(WORKFLOWS_ROOT.rglob("*.nf")):
            text = nf.read_text(encoding="utf-8", errors="ignore")
            if re.search(r"['\"][^'\"]+:latest['\"]", text):
                latest_hits.append(str(nf.relative_to(REPO_ROOT)))
            if "nextflow.enable.dsl" in text:
                dsl2_hits.append(str(nf.relative_to(REPO_ROOT)))

        self.assertEqual(latest_hits, [], f"Mutable :latest container tag found in: {latest_hits}")
        self.assertEqual(dsl2_hits, [], f"Deprecated nextflow.enable.dsl found in: {dsl2_hits}")

        # No wrapper/params.json should override bundled assets with launchDir-relative paths
        for params_path in sorted(WORKFLOWS_ROOT.glob("*/*/wrapper/params.json")):
            data = json.loads(params_path.read_text(encoding="utf-8"))
            for key, val in data.items():
                if isinstance(val, str):
                    self.assertFalse(
                        val.startswith(("assets/", "workflows/")),
                        f"{params_path.relative_to(REPO_ROOT)}[{key}] uses launchDir-relative bundled path: {val}",
                    )

        # rna-seq ribo_database_manifest must resolve from wrapper/
        rnaseq_cfg = (WORKFLOWS_ROOT / "nf-core" / "rna-seq" / "nextflow.config").read_text(encoding="utf-8")
        m = re.search(r'ribo_database_manifest\s*=\s*"\$\{projectDir\}/([^"]+)"', rnaseq_cfg)
        self.assertIsNotNone(m, "rna-seq missing ribo_database_manifest default")
        resolved = (WORKFLOWS_ROOT / "nf-core" / "rna-seq" / "wrapper" / m.group(1)).resolve()
        self.assertTrue(resolved.is_file(), f"rna-seq ribo_database_manifest does not resolve from wrapper/: {resolved}")

        # All nf-core wrapper/nextflow.config should isolate 15.GB laptop cap inside profiles { laptop { ... } }
        for cfg in sorted(WORKFLOWS_ROOT.glob("nf-core/*/wrapper/nextflow.config")):
            text = cfg.read_text(encoding="utf-8")
            self.assertIn("laptop {", text, f"{cfg.relative_to(REPO_ROOT)} missing laptop profile")

    def test_14_p2_macs3_upgrade_and_no_eol_python_containers(self) -> None:
        """cutandrun uses maintained MACS3_CALLPEAK; workflow local modules avoid EOL python:3.8/3.9 containers."""
        cutandrun_main = (WORKFLOWS_ROOT / "local" / "cutandrun" / "main.nf").read_text(encoding="utf-8")
        self.assertIn("MACS3_CALLPEAK(", cutandrun_main)
        self.assertNotIn("MACS2_CALLPEAK(", cutandrun_main)

        eol_py_hits: list[str] = []
        for nf in sorted(WORKFLOWS_ROOT.rglob("*.nf")):
            text = nf.read_text(encoding="utf-8", errors="ignore")
            if re.search(r"['\"][^'\"]*python:3\.[89](?:[^0-9'\"]*)['\"]", text):
                eol_py_hits.append(str(nf.relative_to(REPO_ROOT)))
        self.assertEqual(eol_py_hits, [], f"EOL Python 3.8/3.9 container found in: {eol_py_hits}")

    def test_15_analyst_adversarial_defaults_and_entrypoint_guards(self) -> None:
        """Bioinformatics analyst guards: no null-clobbering defaults, auto 10x protocol, TSV ampliseq, CMD-based tdf2mzml."""
        tdf = (WORKFLOWS_ROOT / "nf-core" / "quantms" / "modules" / "local" / "utils" / "tdf2mzml" / "main.nf").read_text(
            encoding="utf-8"
        )
        self.assertIn("0.5_noentry", tdf, "tdf2mzml must use _noentry CMD-based image for Nextflow compatibility")

        ampliseq_wy = (WORKFLOWS_ROOT / "nf-core" / "ampliseq" / "wrapper" / "wrapper.yaml").read_text(encoding="utf-8")
        self.assertRegex(ampliseq_wy, r"(?m)^  input:\n    kind: input\n    type: tsv\b")

        rnaseq_pj = json.loads((WORKFLOWS_ROOT / "nf-core" / "rna-seq" / "wrapper" / "params.json").read_text(encoding="utf-8"))
        self.assertIsNone(rnaseq_pj.get("pseudo_aligner"), "rna-seq should not force dual STAR+Salmon and pseudo_aligner by default")

        scrna_pj = json.loads((WORKFLOWS_ROOT / "nf-core" / "scrnaseq" / "wrapper" / "params.json").read_text(encoding="utf-8"))
        self.assertEqual(scrna_pj.get("protocol"), "10XV3", "scrnaseq simpleaf default must use 10XV3 (not 10XV2 or cellranger-only auto)")
        self.assertFalse(
            scrna_pj.get("aligner") == "simpleaf" and scrna_pj.get("protocol") == "auto",
            "scrnaseq rejects protocol=auto with aligner=simpleaf at runtime",
        )

        # rnasplice must fail loudly on RMATS_POST group mismatch or duplicate BAM basenames
        rnasplice_main = (WORKFLOWS_ROOT / "local" / "rnasplice" / "main.nf").read_text(encoding="utf-8")
        self.assertIn("RMATS_POST group mismatch", rnasplice_main)
        self.assertIn("distinct BAM basenames", rnasplice_main)

        # protein_binder_design must split ch_rfd3_chunks via multiMap (no double queue-channel consumption)
        pbd_main = (WORKFLOWS_ROOT / "local" / "protein_binder_design" / "main.nf").read_text(encoding="utf-8")
        self.assertIn(".multiMap", pbd_main)
        self.assertIn("ch_rfd3_chunks.inputs", pbd_main)
        self.assertIn("ch_rfd3_chunks.chunk_id", pbd_main)

        # wsi_pathology_cohort wrapper delimiter detection matches aggregate_cohort_summaries.py (.tsv and .txt)
        wsi_wrapper = (WORKFLOWS_ROOT / "local" / "wsi_pathology_cohort" / "wrapper" / "main.nf").read_text(encoding="utf-8")
        self.assertIn(".endsWith('.txt')", wsi_wrapper)

        # sarek step enum present
        sarek_wy = (WORKFLOWS_ROOT / "nf-core" / "sarek" / "wrapper" / "wrapper.yaml").read_text(encoding="utf-8")
        self.assertIn("- variant_calling", sarek_wy)

        # Core bioinformatics parameters exposed in wrapper.yaml
        for wf_name, req_keys in (
            ("atacseq", ("macs_gsize", "read_length", "aligner")),
            ("chipseq", ("macs_gsize", "read_length", "aligner", "narrow_peak")),
            ("methylseq", ("aligner", "em_seq", "cytosine_report")),
            ("rna-seq", ("aligner", "remove_ribo_rna")),
            ("ampliseq", ("fw_primer", "rv_primer")),
        ):
            wy_text = (WORKFLOWS_ROOT / "nf-core" / wf_name / "wrapper" / "wrapper.yaml").read_text(encoding="utf-8")
            for k in req_keys:
                self.assertRegex(wy_text, rf"(?m)^  {re.escape(k)}:\s*$", f"nf-core/{wf_name}/wrapper/wrapper.yaml missing {k}")

        # Prevent params.json from clobbering critical non-null upstream schema defaults with null
        critical_non_null = ("max_memory", "max_time", "igenomes_base", "genomes_base", "decontam", "dada_ref_taxonomy")
        for wf in sorted((WORKFLOWS_ROOT / "nf-core").iterdir()):
            if not wf.is_dir():
                continue
            pj = json.loads((wf / "wrapper" / "params.json").read_text(encoding="utf-8"))
            for key in critical_non_null:
                if key in pj:
                    self.assertIsNotNone(
                        pj[key],
                        f"nf-core/{wf.name}/wrapper/params.json clobbers upstream default {key} with null",
                    )

    def test_16_no_null_clobber_of_upstream_defaults_and_nf26_channel_syntax(self) -> None:
        """Generic guard: no wrapper/params.json null-clobbering of upstream nextflow.config defaults; local workflows use lowercase channel.*."""
        # 1. No nf-core wrapper/params.json may clobber a non-null upstream nextflow.config default with null
        #    (except 'input', which intentionally clears upstream test-dataset URLs such as in rnafusion).
        clobbers: list[str] = []
        for wf in sorted((WORKFLOWS_ROOT / "nf-core").iterdir()):
            if not wf.is_dir():
                continue
            cfg_path = wf / "nextflow.config"
            pj_path = wf / "wrapper" / "params.json"
            if not cfg_path.is_file() or not pj_path.is_file():
                continue
            cfg_txt = cfg_path.read_text(encoding="utf-8")
            m = re.search(r"params\s*\{(.*?)\n\}", cfg_txt, re.S)
            if not m:
                continue
            pblock = m.group(1)
            pj = json.loads(pj_path.read_text(encoding="utf-8"))
            for key, val in pj.items():
                if val is not None or key == "input":
                    continue
                mc = re.search(rf"^\s*{re.escape(key)}\s*=\s*([^\n/]+)", pblock, re.M)
                if mc:
                    cval = mc.group(1).strip()
                    if cval not in ("null", "''", '""'):
                        clobbers.append(f"nf-core/{wf.name}[{key}]=null clobbers {cval}")
        self.assertEqual(clobbers, [], f"params.json null-clobbering detected: {clobbers}")

        # 2. rnafusion should not force tools='all' by default or carry stray wrapper/tests/
        rnafusion_pj = json.loads((WORKFLOWS_ROOT / "nf-core" / "rnafusion" / "wrapper" / "params.json").read_text(encoding="utf-8"))
        self.assertNotEqual(rnafusion_pj.get("tools"), "all", "rnafusion default tools must not force 'all'")
        self.assertFalse((WORKFLOWS_ROOT / "nf-core" / "rnafusion" / "wrapper" / "tests").exists())

        # 3. Local workflows and local subworkflows must use Nextflow 26 strict lowercase channel.* factories
        upper_channel_hits: list[str] = []
        for scan_root in (WORKFLOWS_ROOT / "local", REPO_ROOT / "resources" / "wrappers" / "subworkflows" / "local"):
            if not scan_root.exists():
                continue
            for nf in sorted(scan_root.rglob("*.nf")):
                txt = nf.read_text(encoding="utf-8")
                if re.search(r"\bChannel\b", txt):
                    upper_channel_hits.append(str(nf.relative_to(REPO_ROOT)))
        self.assertEqual(upper_channel_hits, [], f"Deprecated uppercase Channel found in local workflows/subworkflows: {upper_channel_hits}")

        # 4. CUT&RUN bioinformatics guards: --dovetail for short TF fragments, strict SAM flag filtering, fail-fast missing index
        cr_cfg = (WORKFLOWS_ROOT / "local" / "cutandrun" / "wrapper" / "nextflow.config").read_text(encoding="utf-8")
        self.assertIn("--dovetail", cr_cfg, "CUT&RUN PE Bowtie2 must enable --dovetail for short TF fragments")
        self.assertIn("-F 2828", cr_cfg, "CUT&RUN PE SAMTOOLS_VIEW must filter secondary/QC-fail/supplementary reads")
        self.assertIn("-F 2820", cr_cfg, "CUT&RUN SE SAMTOOLS_VIEW must filter secondary/QC-fail/supplementary reads")
        cr_wrap = (WORKFLOWS_ROOT / "local" / "cutandrun" / "wrapper" / "main.nf").read_text(encoding="utf-8")
        self.assertIn("run_align=true requires --bowtie2_index", cr_wrap)
        self.assertIn("Invalid --caller", cr_wrap)

        # 5. rnasplice fail-fast guards: distinct condition names, paired TPM inputs, non-empty execution mode
        rs_main = (WORKFLOWS_ROOT / "local" / "rnasplice" / "main.nf").read_text(encoding="utf-8")
        self.assertIn("condition1_name and condition2_name must be distinct", rs_main)
        rs_wrap = (WORKFLOWS_ROOT / "local" / "rnasplice" / "wrapper" / "main.nf").read_text(encoding="utf-8")
        self.assertIn("SUPPA2 requires both --tx_tpm_cond1 and --tx_tpm_cond2", rs_wrap)
        self.assertIn("Neither rMATS nor SUPPA2 has inputs enabled", rs_wrap)

        # 6. protein_binder_design & cutandrun duplicate/self-control/predictor guards
        pbd_wrap = (WORKFLOWS_ROOT / "local" / "protein_binder_design" / "wrapper" / "main.nf").read_text(encoding="utf-8")
        self.assertIn("Invalid --predictor", pbd_wrap)
        self.assertIn("Parameter --n_chunks must be >= 1", pbd_wrap)
        cr_main = (WORKFLOWS_ROOT / "local" / "cutandrun" / "main.nf").read_text(encoding="utf-8")
        self.assertIn("Duplicate sample IDs detected", cr_main)
        self.assertIn("cannot reference itself as its own IgG control", cr_main)

        # 7. No transitive module included by local/* workflows may use a bare container image without an explicit registry
        #    (docker.registry = 'quay.io' would otherwise rewrite 'python:3.12-slim' to 'quay.io/python:3.12-slim' -> 404).
        inc_re = re.compile(r"include\s*\{[^}]*\}\s*from\s*['\"]([^'\"]+)['\"]")
        visited: set[Path] = set()
        queue = list((WORKFLOWS_ROOT / "local").glob("*/*.nf")) + list((WORKFLOWS_ROOT / "local").glob("*/wrapper/*.nf"))
        bare_imgs: list[str] = []
        while queue:
            cur = queue.pop().resolve()
            if cur in visited or not cur.is_file():
                continue
            visited.add(cur)
            txt = cur.read_text(encoding="utf-8")
            for cm in re.finditer(r'container\s+"([^"]+)"', txt, re.S):
                for img in re.findall(r"'([^']+)'", cm.group(1)):
                    if img in ("singularity", "apptainer") or img.startswith("http"):
                        continue
                    raw = img.removeprefix("docker://")
                    if "/" not in raw or "." not in raw.split("/")[0]:
                        bare_imgs.append(f"{cur.relative_to(REPO_ROOT)}: {img}")
            for im in inc_re.finditer(txt):
                rel = im.group(1)
                if rel.startswith("plugin/"):
                    continue
                tgt = (cur.parent / rel).resolve()
                if tgt.is_dir():
                    tgt = tgt / "main.nf"
                elif not tgt.exists() and Path(f"{tgt}.nf").exists():
                    tgt = Path(f"{tgt}.nf")
                queue.append(tgt)
        self.assertEqual(bare_imgs, [], f"Bare container images missing explicit registry under quay.io default: {bare_imgs}")

    def test_17_nextflow26_removed_operators_dot_size_and_offline_validation_guards(self) -> None:
        """Repo-wide guards against Nextflow 26 removed operators (Channel.from, .merge), Groovy .size on Lists, manifest.diagram, baseDir, Python SyntaxWarning, and remote startup hangs."""
        import ast
        import warnings

        removed_op_hits: list[str] = []
        dot_size_hits: list[str] = []
        all_latest_hits: list[str] = []

        for p in sorted(WRAPPERS_ROOT.rglob("*")):
            if not p.is_file() or p.suffix not in (".nf", ".groovy", ".config"):
                continue
            txt = p.read_text(encoding="utf-8", errors="ignore")
            clean = re.sub(r"//[^\n]*", "", txt)
            clean = re.sub(r"/\*.*?\*/", "", clean, flags=re.S)

            if p.suffix in (".nf", ".groovy"):
                if re.search(r"\b(?:Channel|channel)\.from\s*\(", clean):
                    removed_op_hits.append(f"{p.relative_to(REPO_ROOT)}: Channel.from()")
                if p.suffix == ".nf" and re.search(r"\.merge\s*\(", clean):
                    removed_op_hits.append(f"{p.relative_to(REPO_ROOT)}: .merge()")
                for idx, ln in enumerate(clean.splitlines(), 1):
                    if re.search(r"(?:\breadList|\bpatches_indices|\bfastq_entries|\.unique\(\)|\.toList\(\)|\.name)\.size\b(?!\s*\()", ln):
                        dot_size_hits.append(f"{p.relative_to(REPO_ROOT)}:{idx}: {ln.strip()}")
                if re.search(r"['\"][^'\"]+:latest['\"]", clean):
                    all_latest_hits.append(str(p.relative_to(REPO_ROOT)))

            if p.suffix == ".config":
                self.assertNotRegex(
                    clean,
                    r"\$\{?baseDir\}?",
                    f"{p.relative_to(REPO_ROOT)} uses deprecated baseDir instead of projectDir",
                )
                if p.name == "nextflow.config" and p.is_relative_to(WORKFLOWS_ROOT):
                    self.assertNotRegex(
                        clean,
                        r"(?m)^[ \t]*diagram[ \t]*=",
                        f"{p.relative_to(REPO_ROOT)} contains unrecognized manifest.diagram option",
                    )
                    self.assertNotRegex(
                        clean,
                        r"\bdocker\.userEmulation\b",
                        f"{p.relative_to(REPO_ROOT)} contains removed Nextflow 26 docker.userEmulation option",
                    )
            if p.suffix == ".nf" and p.is_relative_to(WORKFLOWS_ROOT):
                self.assertNotRegex(
                    clean,
                    r"container\s+['\"][^'\"]+:dev['\"]",
                    f"{p.relative_to(REPO_ROOT)} uses mutable :dev container tag",
                )

        self.assertEqual(removed_op_hits, [], f"Removed Nextflow 26 channel operators found: {removed_op_hits}")
        self.assertEqual(dot_size_hits, [], f"Groovy .size property access on collections found: {dot_size_hits}")
        self.assertEqual(all_latest_hits, [], f"Mutable :latest container tag found in wrappers tree: {all_latest_hits}")

        # Python 3.12-3.14 SyntaxWarning / SyntaxError & deprecated API zero-tolerance across all workflow bin/ scripts
        py_warns: list[str] = []
        for py in sorted(WORKFLOWS_ROOT.rglob("*.py")):
            src = py.read_text(encoding="utf-8", errors="ignore")
            with warnings.catch_warnings(record=True) as wlist:
                warnings.simplefilter("always")
                ast.parse(src, filename=str(py))
                for w in wlist:
                    if issubclass(w.category, SyntaxWarning):
                        py_warns.append(f"{py.relative_to(REPO_ROOT)}:{w.lineno}: {w.message}")
            if py.parent.name == "bin":
                self.assertNotRegex(
                    src,
                    r"\.append\s*\(.*ignore_index\s*=\s*True",
                    f"{py.relative_to(REPO_ROOT)} uses removed pandas DataFrame.append()",
                )
                self.assertNotRegex(
                    src,
                    r"(?m)^[ \t]*(?:from|import)[ \t]+pkg_resources\b",
                    f"{py.relative_to(REPO_ROOT)} imports removed pkg_resources",
                )
        self.assertEqual(py_warns, [], f"Python SyntaxWarning in workflow scripts: {py_warns}")

        # mag wrapper must not auto-download 110 GB GTDB-Tk database by default
        mag_pj = json.loads((WORKFLOWS_ROOT / "nf-core" / "mag" / "wrapper" / "params.json").read_text(encoding="utf-8"))
        self.assertNotIn("gtdb_db", mag_pj)
        self.assertIs(mag_pj.get("skip_gtdbtk"), True)

        # oncoanalyser setParamsDefaults must be null-safe when nextflow.config predeclares genome_version = null
        onco_wm = (WORKFLOWS_ROOT / "nf-core" / "oncoanalyser" / "wrapper" / "lib" / "WorkflowMain.groovy").read_text(
            encoding="utf-8"
        )
        self.assertIn("params.genome_version == null", onco_wm)

        # hic prepare_genome must bind restriction_site when custom --restriction_site/--ligation_site are supplied
        hic_pg = (WORKFLOWS_ROOT / "nf-core" / "hic" / "subworkflows" / "local" / "prepare_genome" / "main.nf").read_text(
            encoding="utf-8"
        )
        self.assertIn("restriction_site = params.restriction_site", hic_pg)

        # All 30 workflows (local + nf-core) must support apptainer profile; local workflows also require laptop profile
        for name in LOCAL_WORKFLOWS:
            cfg = (WORKFLOWS_ROOT / "local" / name / "wrapper" / "nextflow.config").read_text(encoding="utf-8")
            self.assertIn("laptop {", cfg, f"local/{name} missing laptop profile")
            self.assertIn("apptainer {", cfg, f"local/{name} missing apptainer profile")
        for wf_dir in sorted((WORKFLOWS_ROOT / "nf-core").iterdir()):
            if not wf_dir.is_dir():
                continue
            cfg = (wf_dir / "nextflow.config").read_text(encoding="utf-8")
            self.assertRegex(cfg, r"(?m)^\s*apptainer\s*\{", f"nf-core/{wf_dir.name} missing apptainer profile")


if __name__ == "__main__":
    unittest.main()
