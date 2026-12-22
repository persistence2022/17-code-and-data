from pathlib import Path
import csv
import openpyxl

root=Path(__file__).resolve().parents[2]
book=openpyxl.load_workbook(root.parent/'Data/Li/Source_workbooks/01 Raw.xlsx',read_only=True,data_only=True)
dest=root/'reference/Li2022_SI'
dest.mkdir(exist_ok=True,parents=True)
for sheet in book:
    fields=next(sheet.iter_rows(min_row=2,max_row=2,values_only=True))
    first=next(i for i,n in enumerate(fields) if str(n).startswith('Laser #1'))
    labels=['source_row','time_s','force_N']+[f'laser_{i+1}_m' for i in range(len(fields)-first-1)]+['piston_m']
    with (dest/f'{sheet.title}_observations.csv').open('w',encoding='utf-8-sig',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(labels)
        for i,row in enumerate(sheet.iter_rows(min_row=4,values_only=True),4):
            if row[1] is not None:
                writer.writerow((i,row[0],row[1],*row[first:]))
book.close()

source=root.parent/'Data/Li/Source_workbooks'
dest=root/'sensitivity/reference'
dest.mkdir(parents=True,exist_ok=True)
with (root/'reference/Li_test_metadata.csv').open(encoding='utf-8-sig') as stream:
    height={row['test_id']:float(row['h_m']) for row in csv.DictReader(stream)}
force=openpyxl.load_workbook(source/'02 Raw_Thinned.xlsx',read_only=True,data_only=True)
moment=openpyxl.load_workbook(source/'03 Calculated_Strain.xlsx',read_only=True,data_only=True)
out=[]
for sheet in force:
    key=sheet.title
    count=4 if key in ('T2','T3','T4') else 5
    depth_row=8 if key in ('T2','T4') else 4
    a=list(sheet.iter_rows(min_row=4,max_row=3+count,values_only=True))
    b=list(moment[key].iter_rows(max_row=depth_row,values_only=True))
    assert b[-1][0]==0
    status=('T1 duplicate FBG sides. Derived M cannot calibrate force independently' if key=='T1'
            else 'two-side FBG derived M. Equilibrium consistency diagnostic only')
    for j,row in enumerate(a):
        col=2*count+j+1
        M=b[-1][col]
        H=row[1]
        Hh=H*height[key]
        out.append(dict(test_id=key,selected_source_row_02=j+4,moment_source_row_03=depth_row,
                        moment_source_column_03_1based=col+1,moment_source_label=b[1][col],
                        source_M_numeric_Nm=M,source_force_N=H,h_m=height[key],Hh_Nm=Hh,
                        M_over_Hh=M/Hh,Hh_over_M=Hh/M,source_time_s=row[0],moment_status=status))
force.close()
moment.close()
with (dest/'Li_all_tests_moment_force_consistency.csv').open('w',newline='',encoding='utf-8') as f:
    wr=csv.DictWriter(f,fieldnames=out[0])
    wr.writeheader()
    wr.writerows(out)
