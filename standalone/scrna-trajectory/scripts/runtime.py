import os,sys
from pathlib import Path

def activate(explicit=None):
    root=Path(os.getenv('SCRNA_PIXI_ROOT','~/projects/scrna_envs')).expanduser()
    default=root/'03-integration/.pixi/envs/scvi/bin/python'
    exe=explicit or os.getenv('TRAJECTORY_PYTHON') or (str(default) if default.is_file() else sys.executable)
    exe=os.path.abspath(os.path.expanduser(exe))
    if exe!=os.path.abspath(sys.executable):
        os.execv(exe,[exe,*sys.argv])
    addon=os.getenv('TRAJECTORY_ADDONS')
    if not addon and Path(exe)==default.absolute() and sys.version_info[:2]==(3,12):
        addon='~/.local/share/scrna-trajectory/scvi-py312-v1'
    if addon and Path(addon).expanduser().is_dir():
        sys.path.insert(0,str(Path(addon).expanduser()))
    return root
