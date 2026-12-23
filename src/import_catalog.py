"""Import the SLATEC tar.gz source archive into a searchable migration inventory.

The archive is read, not extracted or executed. The report classifies original
Fortran decks by their prologue metadata and never marks unported routines executable.
Usage: python src/import_catalog.py slatec_src.tgz
"""
import argparse,json,re,tarfile
from pathlib import Path
from level1 import OPS
import quad,linpack,hermite,series,special,extra_lin
import matrix_blas,adaptive,splines
import spectral,factor,advanced_fn
import singular,sparse,integral_fn,nonlinear
import compact_blas
import fourier,bspline,complex_ops,extrapolate,ode_system
import curvefit,fitting32,complex_gamma,complex_cyl,bessel_sequences,weighted,pencils,selecteig,reductions,eigen24,modified,vectorband,updates,indefinite,banddrivers,conditioning,splinequad,pointpoly,zeros,panels,ordering,incomplete,relative,carlson,airy,krylov,stiff,oscillatory,complex_matrix
PORTS=set(curvefit.NAMES+fitting32.NAMES+complex_gamma.NAMES+complex_cyl.NAMES+bessel_sequences.NAMES+weighted.NAMES+pencils.NAMES+selecteig.NAMES+reductions.NAMES+eigen24.NAMES+modified.NAMES+vectorband.NAMES+updates.NAMES+indefinite.NAMES+banddrivers.NAMES+conditioning.NAMES+splinequad.NAMES+pointpoly.NAMES+zeros.NAMES+panels.NAMES+ordering.NAMES+incomplete.NAMES+relative.NAMES+carlson.NAMES+airy.NAMES+krylov.NAMES+stiff.NAMES+oscillatory.NAMES+complex_matrix.NAMES+fourier.NAMES+bspline.NAMES+complex_ops.NAMES+extrapolate.NAMES+ode_system.NAMES+compact_blas.NAMES+singular.NAMES+sparse.NAMES+integral_fn.NAMES+nonlinear.NAMES+spectral.NAMES+factor.NAMES+advanced_fn.NAMES+matrix_blas.NAMES+adaptive.NAMES+splines.NAMES+special.NAMES+extra_lin.NAMES+series.NAMES+quad.NAMES+linpack.NAMES+hermite.NAMES) | set(OPS) | {'DAXPY','DASUM','IDAMAX','DSWAP'}
def parse_source(name,source):
    deck=re.search(r'^\*DECK\s+(\w+)',source,re.M|re.I)
    def get(tag):
        m=re.search(r'^C\*\*\*'+tag+r'\s+([^\n]+)',source,re.M|re.I)
        return m.group(1).strip() if m else ''
    routine=deck.group(1).upper() if deck else Path(name).stem.upper()
    return {'name':routine,'source_file':name,'gams':get('CATEGORY'),'purpose':get('PURPOSE'),'type':get('TYPE'),'library':get('LIBRARY'),'status':'Adapted Python port (UI unit stride; API signed strides)' if routine in PORTS else 'Pending migration'}
def import_archive(path):
    rows=[]
    with tarfile.open(path,'r:gz') as archive:
        for member in archive:
            if member.isfile() and Path(member.name).suffix.lower() in ('.f','.for','.f77'):
                if member.size>4_000_000:raise ValueError('Unusually large Fortran source file.')
                with archive.extractfile(member) as f:rows.append(parse_source(member.name,f.read().decode('latin1')))
    if not rows:raise ValueError('No Fortran source files found in archive.')
    rows.sort(key=lambda r:(r['gams'],r['name']))
    return {'source':'https://netlib.org/slatec/slatec_src.tgz','message':f'{len(rows)} source files from the supplied archive. Pending entries are not executable.','entries':rows}
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('archive');ap.add_argument('--output',default=str(Path(__file__).resolve().parent.parent/'catalog.json'));a=ap.parse_args();out=import_archive(a.archive);Path(a.output).write_text(json.dumps(out,indent=2),encoding='utf-8');print(out['message'])



