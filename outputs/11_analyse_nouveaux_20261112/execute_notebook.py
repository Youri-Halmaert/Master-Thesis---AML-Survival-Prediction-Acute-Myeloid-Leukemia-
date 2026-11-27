from pathlib import Path
import os,sys,json
import nbformat
from nbclient import NotebookClient
H=Path(__file__).parent
runtime=H/'.runtime';kernel=runtime/'jupyter'/'kernels'/'aml_project';kernel.mkdir(parents=True,exist_ok=True)
(kernel/'kernel.json').write_text(json.dumps({'argv':[sys.executable,'-m','ipykernel_launcher','-f','{connection_file}'],'display_name':'AML project','language':'python'}),encoding='utf-8')
os.environ['JUPYTER_PATH']=str(runtime/'jupyter')
os.environ['JUPYTER_RUNTIME_DIR']=str(runtime/'connections')
os.environ['IPYTHONDIR']=str(runtime/'ipython')
os.environ['MPLCONFIGDIR']=str(H/'.mpl')
path=H/'11_analyse_nouveaux_datasets.ipynb'
nb=nbformat.read(path,as_version=4)
NotebookClient(nb,timeout=120,kernel_name='aml_project',resources={'metadata':{'path':str(H)}}).execute()
nbformat.validate(nb);nbformat.write(nb,path)
assert not any(o.output_type=='error' for c in nb.cells if c.cell_type=='code' for o in c.outputs)
print('Notebook exécuté sans erreur :',sum(c.cell_type=='code' for c in nb.cells),'cellules de code.')
