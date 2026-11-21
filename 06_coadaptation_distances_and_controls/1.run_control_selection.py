#!/usr/bin/env python3
"""Redraw 100 frequency-matched controls with explicit regional exclusions."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from analysis_common import *
import time

def main():
    started=time.time();prepare_inputs()
    target=pd.read_csv(INPUTS/'TOP1_global_frequency_9164.csv')
    assert len(target)==30 and target.variant.nunique()==30
    assert (target.N_strains==N).all() and (target[COUNT_COLS].sum(1)==N).all()
    intervals=make_intervals(target)
    intervals.to_csv(SELECTION/'Excluded_genomic_intervals.csv',index=False)
    excluded=pd.read_csv(INPUTS/'excluded_5707.tsv',sep='\t')
    excluded_positions=set(excluded['pos'].astype(int));assert len(excluded_positions)==5707
    columns=['alignment_position_1based','N_strains']+COUNT_COLS+['count_N','count_other_ambiguous']
    background=pd.read_csv(RAW['background_frequencies'],usecols=columns)
    assert background.alignment_position_1based.is_unique and (background.N_strains==N).all()
    assert (background[COUNT_COLS+['count_N','count_other_ambiguous']].sum(1)==N).all()
    positions=background.alignment_position_1based.to_numpy(dtype=np.int64)
    hit_components=interval_membership(positions,intervals[intervals.region_type=='TOP1_component'])
    hit_cag=interval_membership(positions,intervals[intervals.region_type=='cagPAI_plus_50kb'])
    hit5707=np.isin(positions,np.array(sorted(excluded_positions)))
    ambiguous=(background.count_N.ne(0)|background.count_other_ambiguous.ne(0)).to_numpy()
    keep=~(hit_components|hit_cag|hit5707|ambiguous)
    bg=background.loc[keep].reset_index(drop=True)
    counts=bg[COUNT_COLS].to_numpy(dtype=np.int32);maxima=counts.max(1)
    oldpath=INPUTS/'previous_control_matching.csv';oldsummary={}
    if oldpath.exists():
        old=pd.read_csv(oldpath);p=old.control_position.to_numpy()
        old['inside_TOP1_component']=interval_membership(p,intervals[intervals.region_type=='TOP1_component'])
        old['inside_cagPAI_plus50kb']=interval_membership(p,intervals[intervals.region_type=='cagPAI_plus_50kb'])
        old['excluded_by_corrected_region_rule']=old.inside_TOP1_component|old.inside_cagPAI_plus50kb
        old.to_csv(SELECTION/'Previous_controls_region_overlap_audit.csv',index=False)
        for field in ['inside_TOP1_component','inside_cagPAI_plus50kb','excluded_by_corrected_region_rule']:
            sub=old[old[field]];oldsummary[field]=dict(unique_control_positions=int(sub.control_position.nunique()),assignments=len(sub),replicate_sets=int(sub.replicate.nunique()))
    children=np.random.SeedSequence(SEED).spawn(REPS);mapping=[]
    for replicate,child in enumerate(children,1):
        rng=np.random.default_rng(child);available=np.ones(len(bg),bool);chosen={};details={}
        for index,row in target.iterrows():
            c=np.flatnonzero(available&(counts==row[COUNT_COLS].to_numpy(dtype=np.int32)).all(1))
            if len(c):
                z=int(rng.choice(c));chosen[index]=z;available[z]=False;details[index]=(1,len(c),0)
        for index,row in target.iterrows():
            if index in chosen:continue
            delta=np.abs(maxima-int(row[COUNT_COLS].max()));minimum=int(delta[available].min())
            c=np.flatnonzero(available&(delta==minimum));z=int(rng.choice(c))
            chosen[index]=z;available[z]=False;details[index]=(2,len(c),minimum)
        assert len(set(chosen.values()))==30
        for index,row in target.iterrows():
            z=chosen[index];stage,candidates,delta=details[index];bc=counts[z];tc=row[COUNT_COLS].to_numpy(dtype=np.int32)
            result=dict(replicate=replicate,target_order=index+1,target_variant=int(row.variant),target_gene=row.gene,block_id=row.block_id,control_position=int(bg.iloc[z].alignment_position_1based),round=stage,candidates=candidates,max_state_count_difference=delta,max_state_frequency_difference_pp=100*delta/N,full_state_vector_exact=bool(np.array_equal(tc,bc)),target_gap_count=int(tc[4]),control_gap_count=int(bc[4]),seed_entropy=SEED,seed_spawn_key=replicate-1)
            for label,a,b in zip(['A','C','G','T','gap'],tc,bc):result['target_count_'+label]=int(a);result['control_count_'+label]=int(b)
            mapping.append(result)
    result=pd.DataFrame(mapping);selected=result.control_position.to_numpy()
    assert not interval_membership(selected,intervals).any()
    assert set(selected).isdisjoint(excluded_positions)
    assert result.groupby('replicate').control_position.nunique().eq(30).all()
    result.to_csv(SELECTION/'Control_matching_all_100_replicates.csv',index=False)
    result[result.replicate==1].to_csv(SELECTION/'Control_matching_replicate1.csv',index=False)
    diversity=result.groupby('target_variant',sort=False).agg(unique_controls=('control_position','nunique'),min_candidates=('candidates','min'),max_candidates=('candidates','max'),min_count_difference=('max_state_count_difference','min'),max_count_difference=('max_state_count_difference','max'),round1_sets=('round',lambda x:int((x==1).sum())),round2_sets=('round',lambda x:int((x==2).sum())))
    diversity.to_csv(SELECTION/'Target_sampling_diversity.csv')
    bg.set_index('alignment_position_1based').loc[sorted(set(selected))].reset_index().to_csv(SELECTION/'Selected_control_site_frequencies.csv',index=False)
    qc=dict(status='PASS',random_seed=SEED,replicates=REPS,sites_per_set=30,unique_selected_control_sites=int(result.control_position.nunique()),background_sites_before_filter=len(background),excluded_component_sites=int(hit_components.sum()),excluded_cag_flank_sites=int(hit_cag.sum()),excluded_region_union_sites=int((hit_components|hit_cag).sum()),excluded_5707_sites_in_non5707_background=int(hit5707.sum()),excluded_ambiguous_sites=int(ambiguous.sum()),eligible_background_sites=len(bg),maximum_most_common_count_difference=int(result.max_state_count_difference.max()),round1_assignments=int((result['round']==1).sum()),round2_assignments=int((result['round']==2).sum()),all_controls_outside_regions=True,all_controls_outside_5707=True,unique_within_each_set=True,previous_controls_region_audit=oldsummary,matching_rule='All exact A/C/G/T/gap count-vector matches allocated first in TOP1 order; unmatched targets then sampled uniformly among unused closest maximum-state-count candidates. Same seed and 100 spawned RNG streams as the earlier analysis; only the eligible regional pool changes.',limitation='Fallback matches maximum-state frequency, not gap composition, LD, gene properties, within-population frequencies or ascertainment. Bands reflect control-site sampling only.',elapsed_seconds=time.time()-started)
    json_write(SELECTION/'Control_selection_QC.json',qc)
    print(json.dumps(qc,indent=2),flush=True)

if __name__=='__main__':main()
