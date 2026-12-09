"""Deterministic shared-event and authenticated U3/U5 regression.

External inputs remain caller supplied and are authenticated by the existing
loader. This test exercises refit_parent/parent_ensembles, never sealed Work code.
"""
import argparse
import hashlib
import json
import platform
from pathlib import Path
import sys
import unittest
import numpy as np
import scipy
import test_joint_d_candidate_producer as producer
from joint_d_statistics import (shared_event_draw, ordered_conditional_draw,
    weighted_histogram, effective_poisson_sigma, common_covariance,
    parent_ensembles, StatisticsUnavailable)

ARTIFACTS=None
RECEIPT={"scope":"ROOT-free numerical refits; no ROOT/farm/production admission","parents":[]}

class LocalTests(unittest.TestCase):
    def test_shared_identity_across_roles_and_projections(self):
        pop=dict(source=np.array(["data"]*3),tree=np.array(["prompt"]*3),
                 entry=np.array([2,1,2]),w=np.ones(3))
        second=dict(pop,source=np.array(["data","dummy","data"]))
        q=shared_event_draw(dict(control=pop,application=second),np.random.default_rng(71))
        self.assertEqual(q["control"][0],q["control"][2])
        self.assertEqual(q["control"][0],q["application"][0])
        with self.assertRaisesRegex(StatisticsUnavailable,"missing original"):
            shared_event_draw({"bad":{"w":[1]}},np.random.default_rng(1))
    def test_multiplicity_sumw2_and_signed_zero(self):
        p=dict(w=np.array([2.,-2.]),bins=np.array([1,1]))
        h=weighted_histogram(p,[0.,1.],[3,3],"signed")
        self.assertEqual(h.values[1],0.)
        self.assertEqual(h.variances[1],24.)
        with self.assertRaises(StatisticsUnavailable):
            weighted_histogram(p,[0.,1.],[.5,1],"invalid")
    def test_common_support_not_pairwise_deletion(self):
        d=np.array([[1.,2.],[2.,3.],[np.nan,8.],[4.,np.nan],[4.,6.]])
        c=common_covariance(d,["a","b"])
        self.assertEqual(c["count"],3)
        np.testing.assert_array_equal(c["common"],[True,True,False,False,True])
        np.testing.assert_allclose(c["covariance"],np.cov(d[[0,1,4]],rowvar=False))
        with self.assertRaises(StatisticsUnavailable): common_covariance(d,["a","a"])
    def test_invalid_conditional_sigma_support(self):
        with self.assertRaises(StatisticsUnavailable):
            effective_poisson_sigma([1.],[0.],np.random.default_rng(0))

@unittest.skipUnless(ARTIFACTS, "explicit authenticated inputs required")
class AuthenticatedTests(unittest.TestCase):
    def test_all_parent_draws(self):
        a=ARTIFACTS
        rng=np.random.default_rng(202612040701)
        seed_rng=np.random.default_rng(202612040702)
        counts={"U3":0,"U5":0}
        fixtures={}
        for row in a.schedule["schedule"]:
            key=row["parent"]; setting,ti=key.rsplit("_",1)
            if setting not in fixtures: fixtures[setting]=producer.fixture(a,setting)
            operand=fixtures[setting][-1]["operands"][int(ti)-1]
            bank=a.npz(producer.reference.RELEASE,"results/cohort_"+key+".npz")
            rows=[]
            seed=int(seed_rng.integers(0,2**63))
            sizes=row["source_sizes"]|row["unique_source_tree_entry"]
            for item in parent_ensembles(operand,a.current,order=a.schedule["source_order"],
                sizes=sizes,rng=rng,sigma_rng=np.random.default_rng(seed),draws=128,
                schedule="archived_conditional_ordered_roles"):
                mode,j,result=item["ensemble"],item["draw"],item["result"]
                prefix=mode+"_1.0_"
                available=bool(np.isfinite(bank[prefix+"c"][j]).all())
                self.assertEqual(result["available"],available,(key,mode,j,result.get("reason")))
                record=dict(ensemble=mode,draw=j,available=available,reason=result["reason"])
                if available:
                    counts[mode]+=1
                    fit=result["fit"]; data=result["spectra"]
                    fields={**{n:data[n] for n in ("K","P","W","B","Y","Lfit","Sfit","Liso","Siso","Lref","Vcount","unsupported")},
                        "N":fit["C"],"D":fit["D"],"c":fit["kaon_coefficients"],"d":fit["control_coefficients"],"zero":fit["control_zero"]}
                    errors={}
                    for name,actual in fields.items():
                        expected=bank[prefix+name][j]
                        if name in ("unsupported","zero"):
                            np.testing.assert_array_equal(actual,expected)
                            errors[name]=0.
                        else:
                            errors[name]=producer.compare_array(actual,expected,key+":"+mode+":"+str(j)+":"+name)
                    record["max_abs_errors"]=errors
                rows.append(record)
            RECEIPT["parents"].append(dict(parent=key,sigma_seed=seed,draws=rows))
            print("authenticated statistics",key,"passed",flush=True)
        self.assertEqual(counts,{"U3":1900,"U5":1897})
        RECEIPT["parent_fit_availability"]=counts


    def test_native_combined_support(self):
        from joint_d_statistics import combine_strata
        a=ARTIFACTS;fixtures={setting:producer.fixture(a,setting) for setting in ("Left_lowe","Center_lowe","Left_highe","Center_highe","Right_highe")}
        counts={"complete":0,"retained":0,"single":0,"double":0};details=[]
        for epsilon,settings in (("lowe",("Left","Center")),("highe",("Left","Center","Right"))):
            for ti in range(3):
                strata=[]
                for setting in settings:
                    operand=fixtures[setting+"_"+epsilon][-1]["operands"][ti]
                    bank=a.npz(producer.reference.RELEASE,"results/cohort_"+setting+"_"+epsilon+"_"+str(ti+1)+".npz")
                    bins=np.arange(68,77)
                    data=bank["nominal_1.0_Liso"][0,:9][:,bins].sum(axis=1)
                    mc=bank["nominal_1.0_Lref"][0,:9][:,bins].sum(axis=1)
                    dd=bank["U5_1.0_Liso"][:,:9,bins].sum(axis=-1)
                    mm=bank["U5_1.0_Lref"][:,:9,bins].sum(axis=-1)
                    mask=np.asarray(operand["mask"],bool)[:9]
                    strata.append(dict(stratum_id=setting+"_"+epsilon,keys=list(range(9)),data=data,simc=mc,
                        valid=np.isfinite(data)&np.isfinite(mc),retained=mask,data_draws=dd,simc_draws=mm))
                for kind in ("complete","retained"):
                    value=combine_strata(strata,retained=kind=="retained")
                    counts[kind]+=int(value["valid"].sum())
                    if kind=="retained":
                        counts["single"]+=sum(len(c)==1 for c in value["contributors"])
                        counts["double"]+=sum(len(c)==2 for c in value["contributors"])
                        if epsilon=="lowe" and ti==2:self.assertFalse(value["valid"][4])  # physical phi=0 degrees
                    details.append(dict(epsilon=epsilon,t_index=ti,scope=kind,valid=value["valid"].tolist(),contributors=value["contributors"],common_count=value["common_count"]))
        self.assertEqual(counts,dict(complete=54,retained=53,single=39,double=14))
        RECEIPT["native_combined_support"]=dict(counts=counts,cases=details,scope="conditional archived empirical strata; not extracted physical cross sections")

    def test_archived_covariance_vectors(self):
        a=ARTIFACTS
        name="KaonLT_Joint_D_Task07_No_Fallback_Uncertainty_Review_20261204.zip"
        a.open(name,a.audit[name]["sha256"])
        axes=json.loads(a.read(name,"provenance/AXES.json"))
        saved=a.npz(producer.reference.RELEASE,"results/COVARIANCE_BY_PARENT.npz")
        table=list(producer.csv.DictReader(a.read(producer.reference.RELEASE,
            "results/CORRECTED_SIMULTANEOUS_MODEL.csv").decode().splitlines()))
        receipt=[]
        for parent in a.parents:
            key=parent["setting"]+"_"+str(parent["parent"])
            rows=[r for r in table if r["parent"]==key and r["scope"]=="native" and r["hyperon"]=="Lambda"]
            mask=np.array([next(r for r in rows if int(r["phi"])==j)["retained"]=="True" for j in range(1,10)])
            bank=a.npz(producer.reference.RELEASE,"results/cohort_"+key+".npz")
            for mode in ("U3","U5"):
                prefix=mode+"_1.0_"
                for channel,region,fields in (("Lambda","lambda_peak",("K","B","Sfit","Liso","Lref")),
                    ("Sigma0","sigma_peak",("K","B","Lfit","Siso","Sref"))):
                    bins=axes["regions"][region]["bins"]
                    vector=np.stack([bank[prefix+field][:,:,bins].sum(axis=-1) for field in fields],axis=2)
                    for subset,slots in (("all",np.arange(10)),("physical",np.arange(9)),
                        ("retained",np.flatnonzero(mask) if channel=="Lambda" else np.arange(9))):
                        if not len(slots): continue
                        value=vector[:,slots].reshape(128,-1)
                        label=key+"_"+channel+"_"+mode+"_"+subset
                        if len(saved[label+"_ids"]) < 2:
                            with self.assertRaises(StatisticsUnavailable):
                                common_covariance(value,[(int(j),f) for j in slots for f in fields])
                            self.assertTrue(np.isnan(saved[label+"_cov"]).all())
                            receipt.append(dict(key=label,count=len(saved[label+"_ids"]),available=False,
                                reason="fewer than two common valid realizations"))
                            continue
                        result=common_covariance(value,[(int(j),f) for j in slots for f in fields])
                        np.testing.assert_array_equal(np.flatnonzero(result["common"]),saved[label+"_ids"])
                        producer.compare_array(result["covariance"],saved[label+"_cov"],label)
                        receipt.append(dict(key=label,count=result["count"],rank=result["rank"],order=result["keys"]))
                lam=bank[prefix+"Liso"][:,:9,axes["regions"]["lambda_peak"]["bins"]].sum(axis=-1)
                sig=bank[prefix+"Siso"][:,:9,axes["regions"]["sigma_peak"]["bins"]].sum(axis=-1)
                value=np.column_stack((lam[:,mask],sig))
                label=key+"_"+mode+"_joint_hyperon"
                if len(saved[label+"_ids"]) < 2:
                    with self.assertRaises(StatisticsUnavailable):
                        common_covariance(value,["Lambda:"+str(i) for i in np.flatnonzero(mask)]+["Sigma:"+str(i) for i in range(9)])
                    self.assertTrue(np.isnan(saved[label+"_cov"]).all())
                    receipt.append(dict(key=label,count=len(saved[label+"_ids"]),available=False,
                        reason="fewer than two common valid realizations"))
                    continue
                result=common_covariance(value,["Lambda:"+str(i) for i in np.flatnonzero(mask)]+["Sigma:"+str(i) for i in range(9)])
                np.testing.assert_array_equal(np.flatnonzero(result["common"]),saved[label+"_ids"])
                producer.compare_array(result["covariance"],saved[label+"_cov"],label)
                receipt.append(dict(key=label,count=result["count"],rank=result["rank"],order=result["keys"]))
        RECEIPT["covariance_comparisons"]=receipt
        RECEIPT["covariance_scope"]="independent archived realization vectors through new common_covariance; refits tested separately"



def main():
    global ARTIFACTS
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--artifact-root",type=Path)
    ap.add_argument("--operand-root",type=Path,action="append",default=[])
    ap.add_argument("--receipt",type=Path)
    ap.add_argument("--only-covariance",action="store_true")
    args=ap.parse_args()
    if args.artifact_root:
        ARTIFACTS=producer.reference.Artifacts([args.artifact_root,*args.operand_root])
        AuthenticatedTests.__unittest_skip__=False
        RECEIPT["archives"]=ARTIFACTS.identities
    suite=(unittest.TestSuite([AuthenticatedTests("test_archived_covariance_vectors"),AuthenticatedTests("test_native_combined_support")]) if args.only_covariance
           else unittest.defaultTestLoader.loadTestsFromModule(sys.modules[__name__]))
    result=unittest.TextTestRunner(verbosity=2).run(suite)
    RECEIPT.update(python=sys.version,platform=platform.platform(),numpy=np.__version__,scipy=scipy.__version__,
        tests=result.testsRun,failures=len(result.failures),errors=len(result.errors),
        skips=[str(reason) for _,reason in result.skipped])
    if args.receipt: args.receipt.write_text(json.dumps(RECEIPT,indent=2,allow_nan=False)+"\n")
    return 0 if result.wasSuccessful() else 1
if __name__=="__main__": raise SystemExit(main())
