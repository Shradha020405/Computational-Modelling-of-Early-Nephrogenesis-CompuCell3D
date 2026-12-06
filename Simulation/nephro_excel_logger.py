"""CC3D nephrogenesis Excel logger. Requires: python -m pip install openpyxl numpy"""
import os, math
import numpy as np
from openpyxl import Workbook, load_workbook
from datetime import datetime
from collections import deque

FIELDS = ("WNT1", "WNT4", "FGF8", "RSPO1", "CITED1", "WNT9B")
HEADERS = {
"Field_Summary":["MCS","Field","Sum","Mean","Minimum","Maximum","Std_Dev","Nonzero_Sites","Lattice_Sites"],
"Cell_Tracking":["MCS","Cell_ID","Cell_Type","X_COM","Y_COM","Z_COM","Volume","Target_Volume","Lambda_Volume","Displacement","Speed_lattice_units_per_MCS"],
"Population":["MCS","Total_Cells","Wall","CM","NPCELL","Stroma","BM"],
"Chemotaxis":["MCS","Cell_ID","X_COM","Y_COM","Z_COM","Local_WNT9B","Gradient_X","Gradient_Y","Gradient_Magnitude","Displacement_X","Displacement_Y","Displacement_Magnitude","Speed","Movement_Gradient_Cosine"],
"Differentiation_Events":["MCS","Cell_ID","X_COM","Y_COM","Z_COM","Volume","Local_WNT1","Local_RSPO1","Local_CITED1","Local_WNT9B","WNT1_Threshold"],
"Reversion_Events":["MCS","Cell_ID","X_COM","Y_COM","Z_COM","Volume","Local_WNT1","Local_RSPO1","Local_CITED1","Local_WNT9B","Reason"],
"Mitosis_Events":["MCS","Parent_ID","Daughter_ID","Parent_X","Parent_Y","Parent_Z","Daughter_X","Daughter_Y","Daughter_Z","Parent_Volume","Daughter_Volume","RSPO1_before_check","CITED1_before_check"],
"Run_Parameters": ["Parameter", "Value", "Description"],
"Stroma_Mechanics": ["MCS", "Cell_ID", "X_COM", "Y_COM", "Volume", "Target_Volume", "Lambda_Volume","Perimeter", "Shape_Compactness"],
"Cluster_Analysis": ["MCS", "NPCELL_Count", "Cluster_Count","Largest_Cluster_Size", "Mean_Cluster_Size","Largest_Cluster_Compactness"],
"Population_Fractions": ["MCS", "WNT1_Mean", "WNT1_Maximum","Total_Cells", "CM_Count", "NPCELL_Count","NPCELL_Fraction", "CM_Fraction"]
}

class NephroExcelLogger:
    def __init__(self, output_dir="nephro_output"):

        from datetime import datetime

        # Create a unique folder for every simulation run
        run_id = datetime.now().strftime("%Y%m%d_%H%M%S")

        self.output_dir = os.path.abspath(
            os.path.join(output_dir, f"Run_{run_id}")
        )
        os.makedirs(self.output_dir, exist_ok=True)

        # Folder for concentration snapshots
        self.snapshot_dir = os.path.join(
            self.output_dir, "field_snapshots"
        )
        os.makedirs(self.snapshot_dir, exist_ok=True)

        # Excel workbook
        self.path = os.path.join(
            self.output_dir, f"nephrogenesis_data_{run_id}.xlsx"
        )

        self.previous = {}

        # Always create a fresh workbook for this run
        self.wb = Workbook()

        # Rename the default worksheet
        ws = self.wb.active
        ws.title = "Field_Summary"
        ws.append(HEADERS["Field_Summary"])

        # Create all remaining worksheets
        for name, headers in HEADERS.items():

            if name == "Field_Summary":
                continue

            ws = self.wb.create_sheet(title=name)
            ws.append(headers)

        # Save the initial workbook
        self.save()

    def record_run_parameters(self, parameters):
        ws = self.wb["Run_Parameters"]

        for name, value, description in parameters:
            ws.append([name, value, description])

        self.save()

    def save(self): self.wb.save(self.path)
    @staticmethod
    def xyz(c): return float(c.xCOM),float(c.yCOM),float(c.zCOM)
    @staticmethod
    def sample(f,x,y,z):
        d=f.getDim()
        i=max(0,min(int(round(x)),d.x-1)); j=max(0,min(int(round(y)),d.y-1)); k=max(0,min(int(round(z)),d.z-1))
        return float(f[i,j,k])
    @staticmethod
    def array(f):
        d=f.getDim()
        a=np.empty((d.x,d.y,d.z),dtype=np.float32)
        for x in range(d.x):
            for y in range(d.y):
                for z in range(d.z): a[x,y,z]=float(f[x,y,z])
        return a
    @staticmethod
    def gradient(f,x,y,z):
        d=f.getDim()
        i=max(0,min(int(round(x)),d.x-1)); j=max(0,min(int(round(y)),d.y-1)); k=max(0,min(int(round(z)),d.z-1))
        im,ip=max(i-1,0),min(i+1,d.x-1); jm,jp=max(j-1,0),min(j+1,d.y-1)
        gx=(float(f[ip,j,k])-float(f[im,j,k]))/max(ip-im,1)
        gy=(float(f[i,jp,k])-float(f[i,jm,k]))/max(jp-jm,1)
        return gx,gy
    def local(self,s,c):
        x,y,z=self.xyz(c)
        return {n:self.sample(getattr(s.field,n),x,y,z) for n in FIELDS}
    def transition(self,s,mcs,c,kind,reason=""):
        x,y,z=self.xyz(c); v=self.local(s,c)
        if kind=="Differentiation":
            row=[mcs,c.id,x,y,z,c.volume,v["WNT1"],v["RSPO1"],v["CITED1"],v["WNT9B"],s.WNT1_DIFFERENTIATION_THRESHOLD]
            self.wb["Differentiation_Events"].append(row)
        else:
            row=[mcs,c.id,x,y,z,c.volume,v["WNT1"],v["RSPO1"],v["CITED1"],v["WNT9B"],reason]
            self.wb["Reversion_Events"].append(row)
        self.save()
    def mitosis(self,mcs,p,ch,RSPO1,cited1):
        a=self.xyz(p); b=self.xyz(ch)
        self.wb["Mitosis_Events"].append([mcs,p.id,ch.id,*a,*b,p.volume,ch.volume,RSPO1,cited1])
        self.save()

    def record_spatial_mechanics(self, s, mcs):
    
            dim = s.cellField.getDim()
            nx, ny = dim.x, dim.y
    
            # Store the ID and type occupying each lattice position.
            owner = np.zeros((nx, ny), dtype=np.int32)
            cell_types = {}
    
            for x in range(nx):
                for y in range(ny):
                    cell = s.cellField[x, y, 0]
    
                    if cell is not None:
                        cid = int(cell.id)
                        owner[x, y] = cid
                        cell_types[cid] = int(cell.type)
    
            # Calculate stromal cell area and perimeter.
            for cell in s.cell_list_by_type(s.STROMA):
    
                cid = int(cell.id)
                pixels = np.argwhere(owner == cid)
                area = len(pixels)
    
                if area == 0:
                    continue
    
                perimeter = 0
    
                for x, y in pixels:
                    for dx, dy in ((1, 0), (-1, 0),
                                (0, 1), (0, -1)):
    
                        xx, yy = x + dx, y + dy
    
                        if (xx < 0 or xx >= nx or
                            yy < 0 or yy >= ny or
                            owner[xx, yy] != cid):
                            perimeter += 1
    
                compactness = (
                    4.0 * math.pi * area / (perimeter ** 2)
                    if perimeter > 0 else None
                )
    
                self.wb["Stroma_Mechanics"].append([
                    mcs,
                    cid,
                    float(cell.xCOM),
                    float(cell.yCOM),
                    cell.volume,
                    getattr(cell, "targetVolume", None),
                    getattr(cell, "lambdaVolume", None),
                    perimeter,
                    compactness
                ])
    
            # Identify connected NPCELL clusters using 4-neighbour
            # lattice connectivity.
            npc_ids = {
                int(c.id)
                for c in s.cell_list_by_type(s.NPCELLS)
            }
    
            npc_mask = np.isin(owner, list(npc_ids))
            visited = np.zeros((nx, ny), dtype=bool)
    
            clusters = []
    
            for x in range(nx):
                for y in range(ny):
    
                    if not npc_mask[x, y] or visited[x, y]:
                        continue
    
                    queue = deque([(x, y)])
                    visited[x, y] = True
    
                    cluster_pixels = []
    
                    while queue:
                        px, py = queue.popleft()
                        cluster_pixels.append((px, py))
    
                        for dx, dy in ((1, 0), (-1, 0),
                                    (0, 1), (0, -1)):
    
                            xx, yy = px + dx, py + dy
    
                            if (0 <= xx < nx and 0 <= yy < ny
                                    and npc_mask[xx, yy]
                                    and not visited[xx, yy]):
    
                                visited[xx, yy] = True
                                queue.append((xx, yy))
    
                    clusters.append(cluster_pixels)
    
            sizes = [len(cluster) for cluster in clusters]
    
            if clusters:
                largest = max(clusters, key=len)
                largest_size = len(largest)
    
                largest_mask = set(largest)
                perimeter = 0
    
                for x, y in largest:
                    for dx, dy in ((1, 0), (-1, 0),
                                (0, 1), (0, -1)):
    
                        if (x + dx, y + dy) not in largest_mask:
                            perimeter += 1
    
                largest_compactness = (
                    4.0 * math.pi * largest_size / perimeter**2
                    if perimeter > 0 else None
                )
    
                mean_size = float(np.mean(sizes))
    
            else:
                largest_size = 0
                largest_compactness = None
                mean_size = 0.0
    
            self.wb["Cluster_Analysis"].append([
                mcs,
                len(npc_ids),
                len(clusters),
                largest_size,
                mean_size,
                largest_compactness
            ])
    
    def record_population_fractions(self, s, mcs):

        cm_count = len(s.cell_list_by_type(s.CM))
        npc_count = len(s.cell_list_by_type(s.NPCELLS))
        total = cm_count + npc_count

        wnt1 = self.array(s.field.WNT1)

        npc_fraction = npc_count / total if total else 0
        cm_fraction = cm_count / total if total else 0

        self.wb["Population_Fractions"].append([
            mcs,
            float(wnt1.mean()),
            float(wnt1.max()),
            total,
            cm_count,
            npc_count,
            npc_fraction,
            cm_fraction
        ])

    def snapshot(self,s,mcs):
        # Retrieve all six CC3D concentration fields
        fs = {
            "WNT1": s.field.WNT1,
            "WNT4": s.field.WNT4,
            "FGF8": s.field.FGF8,
            "RSPO1": s.field.RSPO1,
            "CITED1": s.field.CITED1,
            "WNT9B": s.field.WNT9B
        }

        # Convert each concentration field into a NumPy array
        arrays = {
            name: self.array(field)
            for name, field in fs.items()
        }

        # Record concentration statistics in Excel
        ws = self.wb["Field_Summary"]

        for name, a in arrays.items():
            ws.append([
                mcs,
                name,
                float(a.sum()),
                float(a.mean()),
                float(a.min()),
                float(a.max()),
                float(a.std()),
                int(np.count_nonzero(a)),
                int(a.size)
            ])

        # Save complete spatial concentration distributions
        snapshot_path = os.path.join(
            self.snapshot_dir,
            "fields_MCS_%06d.npz" % mcs
        )

        np.savez_compressed(
            snapshot_path,
            MCS=np.int64(mcs),
            **arrays
        )
        fs={n:getattr(s.field,n) for n in FIELDS}
        arrays={n:self.array(f) for n,f in fs.items()}
        ws=self.wb["Field_Summary"]
        for n,a in arrays.items():
            ws.append([mcs,n,float(a.sum()),float(a.mean()),float(a.min()),float(a.max()),float(a.std()),int(np.count_nonzero(a)),int(a.size)])
        np.savez_compressed(os.path.join(self.snapshot_dir,"fields_MCS_%06d.npz"%mcs),MCS=np.int64(mcs),**arrays)

        specs = [("Wall", "WALL"),("CM", "CM"),("npcells", "NPCELLS"),("stroma", "STROMA"),("bm", "BM")]        
        # -------- POPULATION COUNTS --------

        counts = {
            "Wall": len(s.cell_list_by_type(s.WALL)),
            "CM": len(s.cell_list_by_type(s.CM)),
            "NPCELL": len(s.cell_list_by_type(s.NPCELLS)),
            "Stroma": len(s.cell_list_by_type(s.STROMA)),
            "BM": len(s.cell_list_by_type(s.BM))
        }

        cells = list(s.cell_list)

        self.wb["Population"].append([
            mcs,
            len(cells),
            counts["Wall"],
            counts["CM"],
            counts["NPCELL"],
            counts["Stroma"],
            counts["BM"]
        ])
        for label,attr in specs:
            try: counts[label]=len(s.cell_list_by_type(getattr(s,attr)))
            except Exception: counts[label]=None
        cells=list(s.cell_list)
        self.wb["Population"].append([mcs,len(cells),counts["Wall"],counts["CM"],counts["NPCELL"],counts["Stroma"],counts["BM"]])

        current={}
        for c in cells:
            cid=int(c.id); x,y,z=self.xyz(c); old=self.previous.get(cid)
            if old:
                oldm,op=old; dt=mcs-oldm
                dx,dy,dz=x-op[0],y-op[1],z-op[2]
                disp=math.sqrt(dx*dx+dy*dy+dz*dz); speed=disp/dt if dt>0 else None
            else: dx=dy=disp=speed=None
            current[cid]=(mcs,(x,y,z))
            self.wb["Cell_Tracking"].append([mcs,cid,str(c.type),x,y,z,c.volume,getattr(c,"targetVolume",None),getattr(c,"lambdaVolume",None),disp,speed])

            if getattr(s,"NPCELLS",None) is not None and c.type==s.NPCELLS:
                gx,gy=self.gradient(fs["WNT9B"],x,y,z); gm=math.hypot(gx,gy)
                if old:
                    mdx,mdy=x-op[0],y-op[1]; mm=math.hypot(mdx,mdy)
                    cosine=(mdx*gx+mdy*gy)/(mm*gm) if mm>0 and gm>0 else None
                    mspeed=mm/(mcs-oldm) if mcs>oldm else None
                else: mdx=mdy=mm=mspeed=cosine=None
                self.wb["Chemotaxis"].append([mcs,cid,x,y,z,self.sample(fs["WNT9B"],x,y,z),gx,gy,gm,mdx,mdy,mm,mspeed,cosine])
        self.previous=current
        self.record_spatial_mechanics(s, mcs)
        self.record_population_fractions(s, mcs)
        self.save()

    

_LOGGER=None
def get_nephro_logger():
    global _LOGGER
    if _LOGGER is None: _LOGGER=NephroExcelLogger()
    return _LOGGER
