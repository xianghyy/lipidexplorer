import argparse,json,sys
from pathlib import Path
from .config import Settings
from .service import LipidService
from .tools.validate_library import validate_library
from .workflow.runner import WorkflowRunner

def main(argv=None):
 if argv is None: argv=sys.argv[1:]
 if argv and argv[0]=='fragment-catalog':
  from .analysis.semantics import write_review_template
  q=argparse.ArgumentParser(prog='lipidagent fragment-catalog');q.add_argument('--library',default=str(Settings.from_env().library_path));q.add_argument('--output',required=True)
  a=q.parse_args(argv[1:]);print(json.dumps(write_review_template(a.library,a.output),ensure_ascii=False,indent=2));return 0
 if argv and argv[0] in ('science','serve-science'):
  if argv[0]=='serve-science':
   from .analysis.daemon import main as serve
   sys.argv=[sys.argv[0],*argv[1:]]; serve(); return 0
  from .analysis.client import ScienceClient
  q=argparse.ArgumentParser(prog='lipidagent science');q.add_argument('operation');q.add_argument('--params',default='{}');q.add_argument('--input')
  a=q.parse_args(argv[1:]); params=json.loads(Path(a.input).read_text()) if a.input else json.loads(a.params)
  print(json.dumps(ScienceClient().call(a.operation,**params),ensure_ascii=False,indent=2));return 0
 p=argparse.ArgumentParser(prog='lipidagent'); sub=p.add_subparsers(dest='cmd',required=True)
 v=sub.add_parser('validate-library'); v.add_argument('--library',default=str(Settings().library_path))
 i=sub.add_parser('identify'); i.add_argument('--input',required=True); i.add_argument('--library',default=str(Settings().library_path)); i.add_argument('--runs-root',default=None)
 e=sub.add_parser('evidence'); e.add_argument('--run-id',required=True); e.add_argument('--runs-root',default=None)
 c=sub.add_parser('compare'); c.add_argument('--run-id',required=True); c.add_argument('--candidate-id',action='append',required=True); c.add_argument('--runs-root',default=None)
 x=sub.add_parser('explain'); x.add_argument('--run-id',required=True); x.add_argument('--question',required=True); x.add_argument('--runs-root',default=None)
 a=sub.add_parser('run'); a.add_argument('--input',required=True); a.add_argument('--library',default=str(Settings().library_path)); a.add_argument('--runs-root',default=None)
 args=p.parse_args(argv)
 if args.cmd=='validate-library': print(json.dumps(validate_library(args.library),ensure_ascii=False,indent=2)); return 0
 s=Settings(); s=type(s)(library_path=Path(getattr(args,'library',s.library_path)),runs_root=Path(getattr(args,'runs_root',None) or s.runs_root),timeout_seconds=s.timeout_seconds,max_batch_records=s.max_batch_records,max_input_bytes=s.max_input_bytes,input_roots=s.input_roots); svc=LipidService(s)
 if args.cmd in ('identify','run'):
  req=json.loads(Path(args.input).read_text()); out=WorkflowRunner(svc).run(req) if args.cmd=='run' else svc.identify_ms2(req)
 elif args.cmd=='evidence': out=svc.get_evidence(args.run_id)
 elif args.cmd=='explain': out=svc.explain(args.run_id,args.question)
 else: out=svc.compare(args.run_id,args.candidate_id)
 print(json.dumps(out,ensure_ascii=False,indent=2)); return 0
if __name__=='__main__': raise SystemExit(main())
