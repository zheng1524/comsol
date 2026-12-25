"""No gradient imports. Lock both predictions before any label queries."""
from coordinates import *
def predict():
    src=read(C/'source.json');assert src['pass_gate'] and filehash(C/'model.npz')==src['model']
    for k,h in src['code'].items():assert filehash(ROOT/k)==h
    model=load(C/'model.npz')
    record(C/'freeze.json',dict(model=src['model'],criterion=filehash(C/'criterion.json'),decision=filehash(C/'source.json'),predictor=filehash(Path(__file__)),
        holdout='A and 037 already known historically. Programmatic holdout, not a prospective independent test.'))
    for tag in (A,TGT):
        o=observations(tag);b=Space(o)
        u,w,features=predictor(o,b,model)
        pack(C/(tag+'.npz'),direction=u,features=features)
        record(C/(tag+'.json'),dict(signature=b.signature(),direction=sha(u),norm=np.linalg.norm(u),w=sha(w),model=src['model']))
        print('sealed',tag,sha(u))
    record(C/'sealed.json',{t:filehash(C/(t+'.npz')) for t in (A,TGT)})
if __name__=='__main__':predict()
