"""Linux fork adapter for pySCENIC 0.12.1. Keep CLI calculation and writing intact."""
import sys
import multiprocessing as mp
from importlib.metadata import version
from pyscenic.cli import arboreto_with_multiprocessing as cli

def evaluate(index):
    return _fit(index)

class SharedPool:
    def __init__(self,n): self.n=n
    def __enter__(self):return self
    def __exit__(self,*exc):
        if hasattr(self,'pool'):self.pool.__exit__(*exc)
    def imap(self,fn,indices,chunksize=1):
        global _fit
        if fn.func is not cli.run_infer_partial_network or chunksize!=1: raise RuntimeError('Unexpected upstream API')
        _fit=fn
        print('Fork workers inherit input; sending target indices only.',flush=True)
        self.pool=mp.get_context('fork').Pool(self.n)
        return self.pool.imap(evaluate,indices,chunksize=1)

if __name__=='__main__':
    if not sys.platform.startswith('linux'):raise RuntimeError('Linux fork required')
    if version('pyscenic') != '0.12.1':
        raise RuntimeError('linux_fork requires pySCENIC 0.12.1')
    cli.Pool=SharedPool
    cli.main()
