# Environment for the Thal-Kak runs, sourced by s2e_run_queue.sh, s2e_msa_prebuild.sh and s2e_redo_notmpl.sh.
# Copy to $S2_BASE/tools/env_thalkak.sh (or point THALKAK_ENV at your copy). Every cache stays inside $S2_BASE,
# so nothing is written to the home directory.
export S2_BASE=${S2_BASE:?set S2_BASE to the project directory}
export TMPDIR=$S2_BASE/tmp
export PIXI_HOME=$S2_BASE/tools/pixi
export PIXI_CACHE_DIR=$S2_BASE/cache/pixi
export RATTLER_CACHE_DIR=$S2_BASE/cache/pixi
export UV_CACHE_DIR=$S2_BASE/cache/uv
export XDG_CACHE_HOME=$S2_BASE/cache/xdg
export HF_HOME=$S2_BASE/cache/hf
export TORCH_HOME=$S2_BASE/cache/torch
export BOLTZ_CACHE=$S2_BASE/cache/boltz
export CHAI_DOWNLOADS_DIR=$S2_BASE/cache/chai
export PROTENIX_ROOT_DIR=$S2_BASE/cache/protenix
# Boltz-2 looks for its weights in ~/.boltz; a project-local HOME keeps them in $S2_BASE too.
export HOME=$S2_BASE/tools/home
export PATH=$S2_BASE/tools/pixi/bin:$PATH
mkdir -p "$TMPDIR" "$HOME"
