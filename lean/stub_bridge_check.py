import re
def cut(f,start,end):
    s=open(f).read(); a=s.index(start); b=s.index(end,a); return s[a:b]
r3=re.search(r'abbrev R3 .*\n',open('NS/Pair.lean').read()).group(0)
pd=cut('NS/Classical.lean','noncomputable def pd {F','lemma Φ_dx_hasFDerivAt')
defs=cut('NS/Clay.lean','structure SmoothDatum1','/-- **Clay statement (B)**')
br=open('NS/LargeBridge.lean').read()
body=br[br.index('namespace NS')+len('namespace NS\n'):br.rindex('end NS')]
out='import NS.Large\n\n/- GENERATED: definitions copied verbatim from Pair/Classical/Clay, then the text of LargeBridge. -/\nnamespace NS\nopen Finset\nopen scoped ContDiff\n\n'+r3+'\n'+pd+defs+body+'#print axioms NS.feffermanB1_curlEigen\n#print axioms NS.feffermanB1_abc\nend NS\n'
open('BridgeStubCheck.lean','w').write(out)
