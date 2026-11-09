"""Generate small controlled mzML pairs for old-DLL differential validation.

The second sample shifts RT and removes one MS1 precursor to exercise gaps.
These are synthetic fixtures, never represented as biological samples.
"""
from pathlib import Path
import math,base64,struct,json

def array(values,kind):
 raw=base64.b64encode(struct.pack('<'+'d'*len(values),*values)).decode()
 return f'<binaryDataArray encodedLength="{len(raw)}"><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="{kind}" name="array"/><binary>{raw}</binary></binaryDataArray>'
def build(root, mode, *, variant=False, ms2_baseline=0.0):
 scans=[];profile=mode=='profile';aif=mode=='aif';precursor=500.2
 for scan in range(121):
  time=.5+scan*.02 + (.025 if variant else 0.)
  p=math.exp(-((scan-60)/10)**2)*1e5
  q=math.exp(-((scan-67)/8)**2)*8e4
  if variant: p *= 0.8; q = 0.0
  for level,ce in [(1,0),(2,20)]+([(2,40)] if aif else []):
   masses=[500.2,500.8,501.2033548,501.8033548,505.,2000.] if level==1 else [100.1234,150.3456,200.5555,250.2222,300.7777,450.2,500.2,501.2033548,2000.]
   heights=[p,q,p*.1,q*.1,0.,1.] if level==1 else [p*.7,p*.3+q*.5,q*.2,p*.2,0.,q*.6,p*.15,p*.03,1.]
   if ce==40: heights=[h*.7 for h in heights]
   if level==2 and ms2_baseline:
    heights=[h+ms2_baseline for h in heights]
   if profile:
    pairs=[(mz+delta,h*math.exp(-(delta/.004)**2)) for mz,h in zip(masses,heights) for delta in [-.015,-.01,-.005,0,.005,.01,.015]]
    pairs.sort();masses,heights=map(list,zip(*pairs))
   idx=len(scans);typ='MS:1000128' if profile else 'MS:1000127'
   pre=''
   if level==2:
    target,lower,upper=(500.2,.5,.5) if profile else (525.,75.,75.)
    pre=f'<precursorList count="1"><precursor spectrumRef="scan={idx}"><isolationWindow><cvParam cvRef="MS" accession="MS:1000827" name="isolation window target m/z" value="{target}"/><cvParam cvRef="MS" accession="MS:1000828" name="isolation window lower offset" value="{lower}"/><cvParam cvRef="MS" accession="MS:1000829" name="isolation window upper offset" value="{upper}"/></isolationWindow><selectedIonList count="1"><selectedIon><cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="{target}"/></selectedIon></selectedIonList><activation><cvParam cvRef="MS" accession="MS:1000045" name="collision energy" value="{ce}" unitCvRef="UO" unitAccession="UO:0000266" unitName="electronvolt"/></activation></precursor></precursorList>'
   rt=time+(0 if level==1 else ce*.00001)
   scans.append(f'<spectrum index="{idx}" id="scan={idx+1}" defaultArrayLength="{len(masses)}"><cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="{level}"/><cvParam cvRef="MS" accession="MS:1000130" name="positive scan"/><cvParam cvRef="MS" accession="{typ}" name="spectrum type"/><scanList count="1"><scan instrumentConfigurationRef="IC1"><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="{rt}" unitCvRef="UO" unitAccession="UO:0000031" unitName="minute"/></scan></scanList>{pre}<binaryDataArrayList count="2">{array(masses,"MS:1000514")}{array(heights,"MS:1000515")}</binaryDataArrayList></spectrum>')
 text='<?xml version="1.0" encoding="UTF-8"?><mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0"><cvList count="1"><cv id="MS" fullName="PSI-MS" URI="https://purl.obolibrary.org/obo/ms.obo"/></cvList><fileDescription><fileContent><cvParam cvRef="MS" accession="MS:1000580" name="MSn spectrum"/></fileContent></fileDescription><softwareList count="1"><software id="test" version="1.0"/></softwareList><instrumentConfigurationList count="1"><instrumentConfiguration id="IC1"/></instrumentConfigurationList><dataProcessingList count="1"><dataProcessing id="dp"><processingMethod order="0" softwareRef="test"/></dataProcessing></dataProcessingList><run id="controlled" defaultInstrumentConfigurationRef="IC1"><spectrumList count="'+str(len(scans))+'" defaultDataProcessingRef="dp">'+''.join(scans)+'</spectrumList></run></mzML>'
 (root/f'{mode}{"_b" if variant else "_a"}.mzML').write_text(text)
 method={'AcquisitionType':'DDA' if profile else mode.upper() if aif else 'SWATH','MassRangeBegin':490,'MassRangeEnd':510,'MinimumAmplitude':1000,'RetentionTimeEnd':5,'MS2DataType':'Profile' if profile else 'Centroid','MSDataType':'Profile' if profile else 'Centroid'}
 (root/f'{mode}_method.json').write_text(json.dumps(method))
def main():
 import argparse
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('--output', required=True, type=Path)
 args=parser.parse_args(); args.output.mkdir(parents=True, exist_ok=True)
 for mode in ['profile','swath','aif']:
  build(args.output, mode)
  build(args.output, mode, variant=True)

if __name__ == '__main__': main()
