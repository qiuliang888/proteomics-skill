"""Find public candidate studies. Results require manual eligibility checks."""
import argparse
import json
from pathlib import Path

import pandas as pd
from research import Source


def discover(out,term,online):
    src=Source(out/'cohort_cache',online)
    hits=[]
    for page in range(3):
        raw=json.loads(src.get('https://www.ebi.ac.uk/pride/ws/archive/v2/search/projects',
                              dict(keyword=term,pageSize=50,page=page)))
        batch=raw if isinstance(raw,list) else raw.get('_embedded',{}).get('projects')
        if not isinstance(batch,list):
            raise ValueError('Unexpected PRIDE search response')
        for r in batch:
            hits.append([r['accession'],r.get('title'),r.get('projectDescription',''),
                         'https://www.ebi.ac.uk/pride/archive/projects/'+r['accession']])
        if len(batch)<50:
            break
    pd.DataFrame(hits,columns=['accession','title','description','url']).drop_duplicates('accession').to_csv(out/'tables/cohort_candidates.csv',index=False)
    (out/'cohort_sources.json').write_text(json.dumps(src.log,indent=2))
    print(term,len(hits))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--term',required=True)
    p.add_argument('--online',action='store_true')
    discover(**vars(p.parse_args()))
