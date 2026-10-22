"""Build one E+ target's MSA outside the GPU queue, exactly as Thal-Kak `full` would, with a longer ColabFold timeout.

Runs the MSA stage of Thal-Kak's run_full (full_args_from_input + msa_generation) on the target's own input, so the
FASTA, a3m, templates and method_log.yaml land in the target's base_dir with the same seq/stoi/msa keys. The later
`thalkak full` run then logs "MSA already generated with the same parameters" and goes straight to the models.
colabfold_batch is taken from s2e_msa_shim/ (read timeout S2_MSA_READ_TIMEOUT, default 120 s, instead of 6.02 s).
No GPU is used. Exit 0 only if the a3m and method_log.yaml exist afterwards and ColabFold ran with templates.
Usage (from tools/thalkak, in its pixi env): python -I s2e_msa_build.py <input.yaml>
"""
import glob
import json
import os
import shutil
import sys
from collections import namedtuple

HERE = os.path.dirname(os.path.abspath(__file__))
THALKAK = os.environ.get("THALKAK_DIR", os.path.join(os.environ.get("S2_BASE", "."), "tools/thalkak"))
sys.path.insert(0, THALKAK)
os.environ["PATH"] = os.path.join(HERE, "s2e_msa_shim") + os.pathsep + os.environ["PATH"]
os.environ["CUDA_VISIBLE_DEVICES"] = ""

from thalkak import full_args_from_input, setup_logging  # noqa: E402
from MSA.msa_generation import msa_generation  # noqa: E402

setup_logging()
args = full_args_from_input(sys.argv[1])
if args.msa != "colab":
    sys.exit(f"{sys.argv[1]}: msa is {args.msa!r}, this tool is for 'colab' only")
# A template download cut off mid-stream leaves a templates_<n> folder without the pdb70_cs219.ffindex link that
# ColabFold makes after a full download. ColabFold then skips the download because the folder exists, and every later
# try fails ("Could not find CIFs"; 8wdq, 21 Oct). Thal-Kak's cleanup misses these folders (it looks in msa/colab, not
# in its *_env subfolder). Remove them so the templates are downloaded again.
for t in glob.glob(os.path.join(args.base_dir, "msa", args.msa, "*_env", "templates_*")):
    if not os.path.lexists(os.path.join(t, "pdb70_cs219.ffindex")):
        print(f"removing incomplete template folder {t}")
        shutil.rmtree(t)
MsaArgs = namedtuple("MsaArgs", ["msa", "seq", "stoi", "output_dir", "msa_config", "a3m_path", "template_path"])
msa_generation(MsaArgs(msa=args.msa, seq=args.seq, stoi=args.stoi, output_dir=args.base_dir,
                       msa_config=args.msa_config, a3m_path=args.a3m_path, template_path=args.template_path))
msa_dir = os.path.join(args.base_dir, "msa", args.msa)
ok = all(os.path.exists(os.path.join(msa_dir, f)) for f in (f"{args.jobname}.a3m", "method_log.yaml"))
# When colabfold_batch fails, msa_generation quietly reruns it without templates (3 done targets got such MSAs on
# 21 Oct). That is not the E+ setting: drop the method_log so Thal-Kak will not reuse the MSA, and fail.
with open(os.path.join(msa_dir, "config.json")) as f:
    templates = json.load(f).get("use_templates") is True
if ok and not templates:
    os.remove(os.path.join(msa_dir, "method_log.yaml"))
    ok = False
print(f"MSA {'ready' if ok else 'NO TEMPLATES, removed method_log' if not templates else 'MISSING'}: {msa_dir}")
sys.exit(0 if ok else 1)
