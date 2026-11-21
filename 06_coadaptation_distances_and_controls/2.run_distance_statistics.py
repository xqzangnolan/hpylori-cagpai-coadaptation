#!/usr/bin/env python3
"""Recalculate TOP1 + 100 corrected controls directly from allele states.

Exact 2-bit state encodings accelerate the 101 datasets together. The normalized
statistic is the mean of pairwise fractions, not the ratio of pooled counts.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from analysis_common import *
import argparse
import time

def pack(matrix):
    assert matrix.shape[-1]==30 and set(np.unique(matrix))<=set(b'ACGT-')
    packed=np.zeros(matrix.shape[:-1],np.uint64);called=packed.copy()
    lookup=np.zeros(256,np.uint64)
    lookup[ord('C')]=1;lookup[ord('G')]=2;lookup[ord('T')]=3
    for locus in range(30):
        state=matrix[...,locus]
        packed|=lookup[state]<<np.uint64(2*locus)
        called|=(state!=45).astype(np.uint64)<<np.uint64(2*locus)
    return packed,called

def popcount(values):
    values=values-((values>>np.uint64(1))&np.uint64(0x5555555555555555))
    values=(values&np.uint64(0x3333333333333333))+((values>>np.uint64(2))&np.uint64(0x3333333333333333))
    values=(values+(values>>np.uint64(4)))&np.uint64(0x0f0f0f0f0f0f0f0f)
    return ((values*np.uint64(0x0101010101010101))>>np.uint64(56)).astype(np.uint8)

def differences(packed,called,i,j):
    shared=called[i]&called[j];xor=packed[i]^packed[j]
    base=popcount((xor|(xor>>np.uint64(1)))&shared)
    callable_=popcount(shared)
    gap=popcount(called[i]^called[j])
    return base,callable_,gap

def extract_controls(meta,mapping):
    positions=np.array(sorted(mapping.control_position.unique()),dtype=np.int64)
    matrix=RAW['background_matrix'];stat=matrix.stat()
    signature=sha(SELECTION/'Control_matching_all_100_replicates.csv')+sha(INPUTS/'cohort_9164.tsv')+str((stat.st_size,stat.st_mtime_ns))
    signature=hashlib.sha256(signature.encode()).hexdigest()
    cache=SELECTION/'Selected_control_genotypes_9164.npz'
    if cache.exists():
        data=np.load(cache)
        assert str(data['signature'])==signature,'Stale genotype extraction cache; preserve it separately before a changed-input rerun'
        np.testing.assert_array_equal(positions,data['positions'])
        auditpath=SELECTION/'Genotype_extraction_QC.json'
        digest_path=INPUTS/'Large_raw_input_sha256.json'
        if auditpath.exists() and digest_path.exists():
            qc=json.loads(auditpath.read_text());digests=json.loads(digest_path.read_text())
            qc['source_matrix_sha256']=digests[str(matrix)]['sha256'];json_write(auditpath,qc)
        return data['genotypes'],positions
    wanted=set(positions);arrays={};scanned=0
    print(f'Extracting {len(wanted)} selected sites from the raw 9164-strain background matrix',flush=True)
    with matrix.open(encoding='utf-8-sig') as stream:
        header=next(stream).rstrip('\r\n').split('\t')[1:]
        assert header==meta.strain9622.tolist(),'Raw SNP matrix cohort/order mismatch'
        for line in stream:
            pos,body=line.rstrip('\r\n').split('\t',1);position=int(pos);scanned+=1
            if position in wanted:
                states=np.frombuffer(body.replace('\t','').upper().encode('ascii'),dtype=np.uint8).copy()
                assert len(states)==N and set(np.unique(states))<=set(b'ACGT-')
                assert position not in arrays;arrays[position]=states
                if len(arrays)==len(wanted):break
    assert set(arrays)==wanted
    genotypes=np.stack([arrays[p] for p in positions],axis=1)
    frequencies=pd.read_csv(SELECTION/'Selected_control_site_frequencies.csv').set_index('alignment_position_1based')
    for locus,position in enumerate(positions):
        for state,column in zip(b'ACGT-',COUNT_COLS):
            assert np.count_nonzero(genotypes[:,locus]==state)==frequencies.loc[position,column],(position,column)
    assert (stat.st_size,stat.st_mtime_ns)==(matrix.stat().st_size,matrix.stat().st_mtime_ns)
    np.savez_compressed(cache,signature=signature,positions=positions,genotypes=genotypes,strain_order=meta.strain9622.to_numpy(dtype=str))
    digests=json.loads((INPUTS/'Large_raw_input_sha256.json').read_text())
    json_write(SELECTION/'Genotype_extraction_QC.json',dict(status='PASS',selected_positions=len(positions),strains=N,rows_scanned=scanned,all_state_counts_match_frequency_table=True,source_matrix=str(matrix),source_matrix_bytes=stat.st_size,source_matrix_mtime_ns=stat.st_mtime_ns,source_matrix_sha256=digests[str(matrix)]['sha256'],raw_matrix_header_sha256=hashlib.sha256('\t'.join(header).encode()).hexdigest(),cache_signature=signature))
    return genotypes,positions

def load_genotypes(meta,mapping):
    targets=pd.read_csv(INPUTS/'TOP1_global_frequency_9164.csv')
    raw=pd.read_csv(INPUTS/'TOP1_genotypes_long.tsv',sep='\t',dtype=str,keep_default_na=False)
    assert raw[['strain9622','variant']].duplicated().sum()==0
    pivot=raw.pivot(index='strain9622',columns='variant',values='base').loc[meta.strain9622,[str(p) for p in targets.variant]]
    top=np.char.upper(pivot.to_numpy(dtype='U1')).astype('S1').view(np.uint8)
    assert top.shape==(N,30)
    for locus,row in enumerate(targets.itertuples()):
        for state,column in zip(b'ACGT-',COUNT_COLS):assert np.count_nonzero(top[:,locus]==state)==getattr(row,column)
    background,positions=extract_controls(meta,mapping)
    index={int(p):j for j,p in enumerate(positions)}
    replicate_positions=np.array([sub.sort_values('target_order').control_position.to_numpy() for _,sub in mapping.groupby('replicate',sort=True)])
    assert replicate_positions.shape==(REPS,30)
    selected=background[:,np.array([[index[int(p)] for p in row] for row in replicate_positions])]
    genotypes=np.concatenate([top[:,None,:],selected],axis=1)
    assert genotypes.shape==(N,REPS+1,30)
    packed,called=pack(genotypes)
    # Verify every possible state pair, including gap/A, whose bit codes coincide.
    states=np.array(list(b'ACGT-'),dtype=np.uint8)
    artificial=np.repeat(states[:,None,None],30,axis=2)
    pp,cc=pack(artificial);a,b=np.meshgrid(np.arange(5),np.arange(5),indexing='ij')
    bs,cs,gs=differences(pp,cc,a.ravel(),b.ravel())
    joint=(artificial[a.ravel()]!=45)&(artificial[b.ravel()]!=45)
    np.testing.assert_array_equal(bs,((artificial[a.ravel()]!=artificial[b.ravel()])&joint).sum(-1))
    np.testing.assert_array_equal(cs,joint.sum(-1))
    np.testing.assert_array_equal(gs,((artificial[a.ravel()]==45)^(artificial[b.ravel()]==45)).sum(-1))
    rng=np.random.default_rng(20261017);i=rng.integers(N,size=400);j=rng.integers(N,size=400)
    bs,cs,gs=differences(packed,called,i,j)
    joint=(genotypes[i]!=45)&(genotypes[j]!=45)
    np.testing.assert_array_equal(bs,((genotypes[i]!=genotypes[j])&joint).sum(-1))
    np.testing.assert_array_equal(cs,joint.sum(-1))
    np.testing.assert_array_equal(gs,((genotypes[i]==45)^(genotypes[j]==45)).sum(-1))
    np.testing.assert_array_equal(bs+gs,(genotypes[i]!=genotypes[j]).sum(-1))
    print('All 25 state-pair cases and 400 pairs x 101 datasets verified character-by-character',flush=True)
    return packed,called

def compute(meta,packed,called,signature):
    member=pd.read_csv(INPUTS/'group_membership.tsv',sep='\t',dtype=str,keep_default_na=False)
    assert not member[['group','strain9622']].duplicated().any()
    assert set(member.group)==set(GROUPS)
    lookup={s:i for i,s in enumerate(meta.strain9622)}
    assert set(member.strain9622)<=set(lookup)
    plus=(meta.PresenceHP0543=='HP0543+').to_numpy()
    snp=np.load(RAW['genome_pair_distances'],mmap_mode='r')
    assert snp.shape==(N*(N-1)//2,)
    shape=(len(GROUPS),len(CLASSES),NB,REPS+1)
    arrays={name:np.zeros(shape,dtype=np.float64 if name=='qsum' else np.int64) for name in ['qsum','valid','lowcall','bases','callables','total','gap']}
    pairs=np.zeros(shape[:-1],np.int64);sumx=np.zeros(shape[:-1]);support=[];group_counts=[]
    cache=STATISTICS/'checkpoints';cache.mkdir(exist_ok=True)
    for gi,group in enumerate(GROUPS):
        path=cache/f'{gi:02d}_{group.replace(" ","_")}.npz'
        ids=np.array(sorted(lookup[s] for s in member.loc[member.group==group,'strain9622']),dtype=np.int64)
        group_counts.append(dict(group=group,strains=len(ids),cagF_positive=int(plus[ids].sum()),cagF_negative=int((~plus[ids]).sum()),overlaps_parent_population=group=='EAsia_Okinawa'))
        auditpath=cache/f'{gi:02d}_support.csv'
        if path.exists():
            saved=np.load(path);assert str(saved['signature'])==signature,'Stale checkpoint: input signature changed'
            for name in arrays:arrays[name][gi]=saved[name]
            pairs[gi]=saved['pairs'];sumx[gi]=saved['sumx'];support.extend(pd.read_csv(auditpath).to_dict('records'))
            print(group+': restored verified-input checkpoint',flush=True);continue
        aa,bb=np.triu_indices(len(ids),1);i,j=ids[aa],ids[bb]
        condensed=i*(2*N-i-1)//2+j-i-1
        x=snp[condensed];take=(x>=0)&(x<XMAX);i,j,x=i[take],j[take],x[take]
        classes=np.where(plus[i]&plus[j],0,np.where(~plus[i]&~plus[j],2,1))
        code=classes*NB+(x//WIDTH).astype(int)
        pairs[gi]=np.bincount(code,minlength=len(CLASSES)*NB).reshape(len(CLASSES),NB)
        sumx[gi]=np.bincount(code,weights=x,minlength=len(CLASSES)*NB).reshape(len(CLASSES),NB)
        for start in range(0,len(i),12000):
            stop=start+12000;base,callable_,gap=differences(packed,called,i[start:stop],j[start:stop])
            valid=callable_>0;fraction=np.divide(base,callable_,out=np.zeros(base.shape,dtype=float),where=valid)
            assert ((base<=callable_)&(base+gap<=30)).all()
            values={'qsum':fraction,'valid':valid,'lowcall':valid&(callable_<5),'bases':base,'callables':callable_,'total':base+gap,'gap':gap}
            chunk=code[start:stop]
            for bucket in np.unique(chunk):
                ci,bi=divmod(int(bucket),NB);mask=chunk==bucket
                for name,value in values.items():arrays[name][gi,ci,bi]+=value[mask].sum(0,dtype=np.float64 if name=='qsum' else np.int64)
        group_support=[]
        for ci,pairclass in enumerate(CLASSES):
            for bi in range(NB):
                mask=code==ci*NB+bi;used=np.unique(np.r_[i[mask],j[mask]])
                group_support.append(dict(group=group,pair_class=pairclass,bin_index=bi,pairs=int(pairs[gi,ci,bi]),n_distinct_strains=len(used),n_distinct_plus_strains=int(plus[used].sum()),n_distinct_minus_strains=int((~plus[used]).sum()),mean_genome_SNP_distance=float(sumx[gi,ci,bi]/pairs[gi,ci,bi]) if pairs[gi,ci,bi] else np.nan))
        support.extend(group_support);pd.DataFrame(group_support).to_csv(auditpath,index=False)
        np.savez_compressed(path,signature=signature,pairs=pairs[gi],sumx=sumx[gi],**{name:array[gi] for name,array in arrays.items()})
        print(f'{group}: {len(ids)} strains, {len(i):,} pairs x 101 datasets complete',flush=True)
    pd.DataFrame(group_counts).to_csv(STATISTICS/'Group_strain_counts.csv',index=False)
    return arrays,pairs,sumx,pd.DataFrame(support)

def export(arrays,pairs,sumx,support):
    valid=arrays['valid'];means=np.divide(arrays['qsum'],valid,out=np.full(valid.shape,np.nan),where=valid>0)
    meanx=np.divide(sumx,pairs,out=np.full(sumx.shape,np.nan),where=pairs>0)
    meanraw={output:np.divide(arrays[source],pairs[...,None],out=np.full(valid.shape,np.nan),where=pairs[...,None]>0) for source,output in [('total','mean_total'),('bases','mean_base'),('gap','mean_gap'),('callables','mean_callables')]}
    jointeligible=(valid.min(-1)>=MIN_PAIRS)&(pairs>=MIN_PAIRS)
    assert np.all(arrays['total']==arrays['bases']+arrays['gap'])
    assert np.all(valid<=pairs[...,None]) and np.nanmin(means)>=0 and np.nanmax(means)<=1
    np.savez_compressed(STATISTICS/'Distance_component_arrays.npz',**arrays,pairs=pairs,sumx=sumx,mean_x=meanx,means=means,jointeligible=jointeligible,groups=np.array(GROUPS),classes=np.array(CLASSES),**meanraw)
    rows=[];envelopes=[]
    for gi,group in enumerate(GROUPS):
        for ci,pairclass in enumerate(CLASSES):
            for bi in range(NB):
                for ds in range(REPS+1):
                    count=int(pairs[gi,ci,bi]);v=int(valid[gi,ci,bi,ds]);bases=int(arrays['bases'][gi,ci,bi,ds]);calls=int(arrays['callables'][gi,ci,bi,ds])
                    rows.append(dict(dataset='TOP1' if ds==0 else 'Control',replicate=ds,group=group,pair_class=pairclass,bin_index=bi,SNP_window_lower=bi*WIDTH,SNP_window_upper_exclusive=(bi+1)*WIDTH,pairs=count,valid_fraction_pairs=v,zero_callable_pairs=count-v,valid_pairs_with_fewer_than_5_callable_loci=int(arrays['lowcall'][gi,ci,bi,ds]),mean_genome_SNP_distance=meanx[gi,ci,bi],sum_pairwise_base_fraction=arrays['qsum'][gi,ci,bi,ds],mean_pairwise_base_fraction=means[gi,ci,bi,ds],sum_base_differences=bases,sum_jointly_base_callable=calls,sum_total_differences=int(arrays['total'][gi,ci,bi,ds]),sum_gap_base_differences=int(arrays['gap'][gi,ci,bi,ds]),mean_total=meanraw['mean_total'][gi,ci,bi,ds],mean_base_base=meanraw['mean_base'][gi,ci,bi,ds],mean_gap_base=meanraw['mean_gap'][gi,ci,bi,ds],mean_jointly_base_callable=meanraw['mean_callables'][gi,ci,bi,ds],pooled_base_fraction=bases/calls if calls else np.nan,retained_for_common_comparison=bool(jointeligible[gi,ci,bi])))
                for metric,data in [('normalized',means),('total',meanraw['mean_total']),('base_only',meanraw['mean_base']),('gap_base',meanraw['mean_gap']),('callable',meanraw['mean_callables'])]:
                    values=data[gi,ci,bi,1:];quantiles=np.quantile(values,[.025,.975]) if np.isfinite(values).all() else [np.nan,np.nan]
                    envelopes.append(dict(group=group,pair_class=pairclass,bin_index=bi,SNP_window_lower=bi*WIDTH,SNP_window_upper_exclusive=(bi+1)*WIDTH,pairs=int(pairs[gi,ci,bi]),mean_genome_SNP_distance=meanx[gi,ci,bi],metric=metric,TOP1=data[gi,ci,bi,0],control_mean=float(values.mean()),control_p025=quantiles[0],control_p975=quantiles[1],retained=bool(jointeligible[gi,ci,bi])))
    pd.DataFrame(rows).to_csv(STATISTICS/'All_datasets_bin_statistics.csv',index=False,float_format='%.17g')
    pd.DataFrame(envelopes).to_csv(STATISTICS/'Raw_bin_control_envelopes.csv',index=False,float_format='%.17g')
    support['retained_for_common_comparison']=jointeligible.ravel()
    support.to_csv(STATISTICS/'Window_pair_strain_support.csv',index=False)
    clone_reference=INPUTS/'previous_pair_strain_clone_audit.csv'
    audit_status='Not available; no clone-related inference made'
    if clone_reference.exists():
        previous=pd.read_csv(clone_reference)
        keys=['group','pair_class','bin_index']
        aligned=previous.set_index(keys).loc[support.set_index(keys).index].reset_index()
        for column in ['pairs','n_distinct_strains','n_distinct_plus_strains','n_distinct_minus_strains']:
            np.testing.assert_array_equal(aligned[column].to_numpy(),support[column].to_numpy())
        np.testing.assert_allclose(aligned.mean_genome_SNP_distance,support.mean_genome_SNP_distance,atol=1e-9,equal_nan=True)
        aligned['retained_normalized_all_101_datasets']=jointeligible.ravel()
        aligned['audit_source']='Existing immutable Clone_Id audit; per-bin pair/strain counts and mean genome SNP distance independently reverified in this rerun. No clone filtering applied.'
        aligned.to_csv(STATISTICS/'Window_pair_strain_clone_audit.csv',index=False)
        audit_status='Existing clone audit reused only after exact pair/strain support and mean-distance checks; clone IDs were not recalculated and no pairs filtered'
    return means,meanraw,jointeligible,audit_status

def verify_top1(arrays,pairs,sumx,means):
    result={}
    path=INPUTS/'previous_TaskC_bin_means.csv'
    if path.exists():
        previous=pd.read_csv(path);previous=previous[previous.dataset=='TOP1'].set_index(['group','pair_class','bin_index']);error=0.;rawerror=0.
        for gi,g in enumerate(GROUPS):
            for ci,c in enumerate(CLASSES):
                for bi in range(NB):
                    row=previous.loc[(g,c,bi)]
                    assert pairs[gi,ci,bi]==row.pairs
                    for old,new in [('sum_total','total'),('sum_base_base','bases'),('sum_gap_base','gap'),('sum_jointly_base_callable','callables')]:
                        if old in row.index:assert arrays[new][gi,ci,bi,0]==row[old],(g,c,bi,old)
                    assert arrays['valid'][gi,ci,bi,0]==row.pairs_with_callable_loci
                    if arrays['valid'][gi,ci,bi,0]:error=max(error,abs(means[gi,ci,bi,0]-row.mean_pairwise_base_fraction))
                    if pairs[gi,ci,bi]:
                        for old,new in [('mean_total','total'),('mean_base_base','bases'),('mean_gap_base','gap'),('mean_jointly_base_callable','callables')]:
                            rawerror=max(rawerror,abs(arrays[new][gi,ci,bi,0]/pairs[gi,ci,bi]-row[old]))
        assert error<1e-11 and rawerror<1e-11
        result['TOP1_normalized_max_absolute_error_vs_previous_TaskC']=error
        result['TOP1_raw_component_mean_max_absolute_error_vs_previous_TaskC']=rawerror
        result['TOP1_pair_counts_and_raw_sums_vs_TaskC']='PASS'
    oldarrays=INPUTS/'previous_normalized_arrays.npz'
    if oldarrays.exists():
        old=np.load(oldarrays)
        assert old['groups'].tolist()==GROUPS and old['classes'].tolist()==CLASSES
        np.testing.assert_array_equal(pairs,old['pairs']);np.testing.assert_allclose(sumx,old['sumx'],atol=1e-8)
        for name in ['valid','lowcall','bases','callables']:np.testing.assert_array_equal(arrays[name][...,0],old[name][...,0])
        np.testing.assert_allclose(means[...,0],old['means'][...,0],rtol=0,atol=1e-11,equal_nan=True)
        result['TOP1_and_pair_support_reproduction_vs_previous_normalized']='PASS'
    return result

def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--skip-qa-references',action='store_true',help='Compute only; skip optional old-result QA, not input/encoding checks')
    args=parser.parse_args();started=time.time()
    assert (SELECTION/'Control_selection_QC.json').exists(),'Run run_control_selection.py first'
    meta=read_meta();mapping=pd.read_csv(SELECTION/'Control_matching_all_100_replicates.csv')
    assert len(mapping)==REPS*30 and mapping.groupby('replicate').control_position.nunique().eq(30).all()
    packed,called=load_genotypes(meta,mapping)
    fingerprints={name:sha(INPUTS/name) for name in SMALL}
    fingerprints['mapping']=sha(SELECTION/'Control_matching_all_100_replicates.csv')
    fingerprints['SNP_pair_distance_sha256']=sha(RAW['genome_pair_distances'])
    signature=hashlib.sha256(json.dumps(fingerprints,sort_keys=True).encode()).hexdigest()
    arrays,pairs,sumx,support=compute(meta,packed,called,signature)
    means,rawmeans,jointeligible,audit_status=export(arrays,pairs,sumx,support)
    reference_qa={} if args.skip_qa_references else verify_top1(arrays,pairs,sumx,means)
    qc=dict(status='PASS',retained_TOP1_sites=30,control_sets=REPS,control_seed=SEED,GWAS_rerun=False,TOP1_reselected=False,regional_control_pool_corrected=True,groups=GROUPS,classes=CLASSES,metrics_shape=list(arrays['valid'].shape),formula='For each strain pair and each 30-locus panel: different A/C/G/T states / jointly A/C/G/T callable loci; then mean of these per-pair fractions. Total = base-base + gap-base count. Gap-gap is equal and contributes zero.',zero_callable_rule='Undefined per-pair fraction excluded; never replaced by zero. Valid pair counts recorded for every replicate.',common_bin_rule='>=10 valid pairs for TOP1 and each of 100 controls; [0,65000), 5000-SNP windows',minimum_valid_pairs=MIN_PAIRS,characterwise_validation='PASS: all 25 state-pair cases and 400 random pairs for all 101 datasets',pair_observations_including_overlapping_Okinawa=int(pairs.sum()),TOP1_zero_callable_pair_observations=int((pairs-arrays['valid'][...,0]).sum()),control_zero_callable_pair_observations=int((pairs[...,None]-arrays['valid'][...,1:]).sum()),common_retained_class_windows=int(jointeligible.sum()),raw_total_equals_base_plus_gap=True,clone_audit=audit_status,source_fingerprints=fingerprints,checkpoint_signature=signature,elapsed_seconds=time.time()-started,uncertainty='Empirical control-site sampling, not independent biological replicates, a significance test, or a held-out ascertainment null',**reference_qa)
    json_write(STATISTICS/'Distance_statistics_QC.json',qc);print(json.dumps(qc,indent=2),flush=True)

if __name__=='__main__':main()
