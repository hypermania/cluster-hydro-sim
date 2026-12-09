"""Generate a reproducible endpoint table without waiting for PDF rendering."""
import argparse
import json
from pathlib import Path
from plot_plan import load_case, summary
from plot_december import retained_prefix


def table_row(case, result):
    status=result['status']
    label='failed' if status.startswith('failed:') else {
        'final_time':'horizon','density_limit':'density','step_limit':'steps'}[status]
    name=case['name'].replace('_',r'\_')
    return (rf'{name} & {label} & {result["last_time_trh"]:.6g} & '
            rf'{result["last_time_trh"]*case["units"]["trh_gyr"]:.4g} & '
            rf'{result["final_retained_mass"]:.4g} & '
            rf'{result["formed_binaries"]:.4g} \\'+'\n')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('campaign',type=Path);args=parser.parse_args()
    root=args.campaign
    cases=json.loads((root/'manifest.json').read_text())['cases']
    summaries={};rows=[]
    for case in cases:
        path=root/case['name'];h,c,r,status=load_case(path)
        h,c,r,prefix=retained_prefix(h,c,r)
        result=summary(path,h,c,status);result.update(prefix)
        result['last_time_gyr']=float(h[-1,1]*case['units']['trh_gyr'])
        summaries[case['name']]=result
        rows.append(table_row(case,result))
    (root/'retained_summary.json').write_text(json.dumps(summaries,indent=2)+'\n')
    table=(r'\begin{longtable}{llrrrr}'+'\n'+r'\toprule'+'\n'+
        r'Case & Stop & $t/t_{\rm rh,0}$ & $t$ [Gyr] & $M/M_0$ & $N_{b,\rm formed}$ \\'+'\n'+
        r'\midrule\endhead'+'\n'+''.join(rows)+r'\bottomrule\end{longtable}'+'\n')
    (root/'results-table.tex').write_text(table)
    print(f'{len(rows)} retained histories summarized')


if __name__=='__main__':main()
