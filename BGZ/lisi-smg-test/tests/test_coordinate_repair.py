"""Bounded, independent checks of the repaired coordinate realization certificate."""
from pathlib import Path
from collections import Counter,defaultdict
from itertools import combinations
import hashlib,json
import numpy as np
from src.geometry_loader import load_coordinates,load_adjacency

ROOT=Path(__file__).resolve().parents[1]
GEO=ROOT/'reference_geometry'

def inputs():
    record=json.loads((ROOT/'artifacts/coordinate_repair.json').read_text())
    coords=load_coordinates(GEO/'120cell_vertices.repaired.txt')
    graph=load_adjacency(GEO/'120cell_adjacency.txt',name='repaired 120-cell')
    X=np.array([coords.coordinates[i] for i in range(1,601)])
    return record,graph,X

def test_original_preserved_and_repaired_payload_has_600_unique_rows():
    record,_,X=inputs()
    assert hashlib.sha256((GEO/'120cell_vertices.txt').read_bytes()).hexdigest()==record['original_sha256']
    assert hashlib.sha256((GEO/'120cell_vertices.repaired.txt').read_bytes()).hexdigest()==record['repaired_sha256']
    assert X.shape==(600,4)
    assert len({tuple(v) for v in X})==600
    assert np.ptp(np.linalg.norm(X,axis=1))<2e-9

def test_full_nearest_neighbor_graph_matches_supplied_ids():
    _,graph,X=inputs()
    d=((X[:,None,:]-X[None,:,:])**2).sum(2)
    smallest=d[d>1e-9].min()
    rows,cols=np.where(np.isclose(d,smallest,atol=2e-9))
    edges={tuple(sorted((int(i)+1,int(j)+1))) for i,j in zip(rows,cols) if i<j}
    assert edges==graph.source_edges()
    assert len(edges)==1200
    assert Counter(np.bincount(rows,minlength=600))=={4:600}

def test_all_300_antipodal_pairs():
    _,_,X=inputs()
    norms=((X[:,None,:]+X[None,:,:])**2).sum(2)
    antipodal=np.isclose(norms,0,atol=1e-15)
    assert np.all(antipodal.sum(axis=1)==1)
    assert np.count_nonzero(np.triu(antipodal,1))==300

def test_independent_tetrahedral_dual_certificate():
    record,graph,X=inputs();R=np.array(record['native_root_coordinates'])
    distances=((R[:,None,:]-R[None,:,:])**2).sum(2)
    edge=distances[distances>1e-10].min()
    adjacency=np.isclose(distances,edge,atol=1e-9)
    assert R.shape==(120,4) and np.all(adjacency.sum(axis=1)==12)
    faces=defaultdict(list);Y=np.zeros((600,4))
    mapping=record['source_ids_to_native_tetrahedra']
    assert set(mapping)=={str(i) for i in range(1,601)}
    assert len({tuple(v) for v in mapping.values()})==600
    for source_id,tetra in mapping.items():
        assert len(set(tetra))==4
        assert all(adjacency[u,v] for u,v in combinations(tetra,2))
        for face in combinations(sorted(tetra),3):faces[face].append(int(source_id))
        Y[int(source_id)-1]=R[tetra].mean(axis=0)
    assert len(faces)==1200 and all(len(v)==2 for v in faces.values())
    assert {tuple(sorted(v)) for v in faces.values()}==graph.source_edges()
    expected=record['scale']*Y@np.array(record['rotation'])
    assert np.max(np.abs(expected-X))<5.1e-11

def test_source_frame_agreement_and_identified_corruptions():
    record,_,X=inputs()
    old=load_coordinates(GEO/'120cell_vertices.txt')
    delta=np.linalg.norm(np.array([old.coordinates[i] for i in range(1,601)])-X,axis=1)
    assert np.flatnonzero(delta>=1e-3).tolist()==[326,551,577]
    assert delta[delta<1e-3].max()<1e-4
    assert record['severely_corrupted_source_ids']==[327,552,578]
