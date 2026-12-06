"""
Rewritten CompuCell3D nephrogenesis steppables.

Required XML cell types: WALL, BM, CM
Required PDE fields: WNT9B, RSPO1, CITED1

Note: RSPO1/CITED1 stopping thresholds below are WHOLE-LATTICE SUMS,
not local concentrations or lattice averages.
"""

import math
import random
import numpy as np
from nephro_excel_logger import get_nephro_logger
from cc3d.core.PySteppables import SteppableBasePy, MitosisSteppableBase


class newsim_nephroSteppable(SteppableBasePy):
    def __init__(self, frequency=1):
        SteppableBasePy.__init__(self, frequency)
        self.CM_TARGET_VOLUME = 8.0
        self.CM_LAMBDA_VOLUME = 20.0

    def start(self):

        self.logger = get_nephro_logger()

        self.WNT9B_secretor = self.get_field_secretor("WNT9B")
        self.RSPO1_secretor = self.get_field_secretor("RSPO1")
        self.CITED1_secretor = self.get_field_secretor("CITED1")
        self.WNT1_secretor = self.get_field_secretor("WNT1")
        self.FGF8_secretor = self.get_field_secretor("FGF8")
        self.WNT4_secretor = self.get_field_secretor("WNT4")

        # WALL: central vertical section
        for x in range(40, 60, 10):
            for y in range(0, 60, 10):
                cell = self.newCell(self.WALL)
                self.cellField[x:x+10, y:y+10, 0] = cell

        # WALL: horizontal extensions
        for x in list(range(20, 40, 10)) + list(range(60, 80, 10)):
            cell = self.newCell(self.WALL)
            self.cellField[x:x+10, 50:60, 0] = cell

        # BM: one-site cells around the horizontal WALL section
        bm_positions = set()
        for x in range(20, 80):
            bm_positions.add((x, 60))
            bm_positions.add((x, 49))
        for y in range(49, 61):
            bm_positions.add((19, y))
            bm_positions.add((80, y))

        for x, y in sorted(bm_positions):
            if self.cellField[x, y, 0] is None:
                cell = self.newCell(self.BM)
                self.cellField[x, y, 0] = cell
                cell.targetVolume = 1.0
                cell.lambdaVolume = 10.0

        # -------- STROMA CELL INITIALISATION --------

        for x in range(0, 100, 5):
            for y in range(0, 80, 5):
                # Block 1:
                # x = 0 to 40 and 60 to 100, y = 0 to 45
                block1 = ((0 <= x and x + 1 < 40 or 60 <= x and x + 1 < 100)and 0 <= y and y + 1 < 45)
                
                # Block 2:
                # x = 0 to 10 and 90 to 100, y = 45 to 70
                block2 = ((0 <= x and x + 1 < 10 or 90 <= x and x + 1 < 100)and 45 <= y and y + 1 < 75)
                
                # Block 3:
                # x = 0 to 100, y = 70 to 80
                block3 = (0 <= x and x + 1 < 100 and 65 <= y and y + 1 < 75)
                
                #block 4:
                #block4 = (30 <= x and x + 1 < 70 and 62 <= y and y + 1 < 65)
                
                if not (block1 or block2 or block3):
                    continue

                # Ensure all 4 sites are empty
                if any(
                    self.cellField[x + i, y + j, 0] is not None
                    for i in range(2)
                    for j in range(2)):
                    continue

                cell = self.newCell(self.STROMA)
                self.cellField[x:x+2, y:y+2, 0] = cell

        stroma_extra = set()
        
        for x in range(30, 60):
            stroma_extra.add((x, 62))
            stroma_extra.add((x, 65))


        for x, y in stroma_extra:

            cell = self.newCell(self.STROMA)
            self.cellField[x:x+2, y:y+2, 0] = cell


        # CM: 2 x 2 patches on either side; skip occupied sites
        for x_range in (range(10, 30, 2), range(70, 90, 2)):
            for x in x_range:
                for y in range(45, 65, 2):
                    occupied = any(
                        self.cellField[x+dx, y+dy, 0] is not None
                        for dx in range(2) for dy in range(2)
                    )
                    if occupied:
                        continue

                    cell = self.newCell(self.CM)
                    self.cellField[x:x+2, y:y+2, 0] = cell
                    cell.targetVolume = self.CM_TARGET_VOLUME
                    cell.lambdaVolume = self.CM_LAMBDA_VOLUME

        print(
            "Initialization complete: "
            f"CM={len(self.cell_list_by_type(self.CM))}, "
            f"WALL={len(self.cell_list_by_type(self.WALL))}, "
            f"BM={len(self.cell_list_by_type(self.BM))}"
        )


class chemoGradientSteppable(SteppableBasePy):
    def __init__(self, frequency=1):
        SteppableBasePy.__init__(self, frequency)

        # These are sums over all lattice sites, not per-cell values.
        # ---------------- CITED1 CONTROL ----------------

        self.CITED1_SECRETION_RATE = 5.0
        self.CITED1_START_MCS = 150

        # Whole-lattice CITED1 thresholds
        self.CITED1_HIGH_THRESHOLD = 58352.91
        self.CITED1_LOW_THRESHOLD = 20000.0

        self.CITED1_SECRETION_ACTIVE = True

        # ---------------- RSPO1 CONTROL ----------------

        self.RSPO1_SECRETION_RATE = 2.0

        # Whole-lattice RSPO1 threshold
        self.RSPO1_HIGH_THRESHOLD = 58352.91

        self.RSPO1_SECRETION_ACTIVE = False
        self.RSPO1_TRIGGERED = False

        # ---------------- WNT1 CONTROL ----------------

        self.WNT1_ACTIVE = False
        self.stop_WNT1 = False
        self.stop_NPCELL_DIFFERENTIATION = False
        self.differentiation_done = False

        self.CITED1_START_MCS = 100

        self.CM_SECRETION_RATE = 5.0
        self.WNT9B_SECRETION_RATE = 20
        self.SECRETION_START_MCS = 50

        self.WNT1_SECRETION_RATE = 5.0
        self.WNT1_DIFFERENTIATION_THRESHOLD = 10.0
        self.WNT1_TOTAL_LIMIT = 58352.93

        self.WNT1_ACTIVE = False
        self.stop_WNT1 = False
        self.stop_NPCELL_DIFFERENTIATION = False
        self.differentiation_done = False

        self.WNT1_LIMIT_REACHED = False
        self.WNT1_LIMIT_MCS = None

        self.WNT9B_DELAY = 1
        self.WNT9B_SECRETION_ACTIVE = False

        self.FGF8_SECRETION_RATE = 5.0
        self.WNT4_SECRETION_RATE = 5.0

        # Region in which NPCELLs are allowed to remain differentiated
        self.REGION_X_MIN = 20
        self.REGION_X_MAX = 80
        self.REGION_Y_MIN = 20
        self.REGION_Y_MAX = 50
        self.REVERSION_START_MCS = 1500

    def start(self):

        self.logger = get_nephro_logger()
        self.current_mcs = 0

       
        self.WNT9B_secretor = self.get_field_secretor("WNT9B")
        self.RSPO1_secretor = self.get_field_secretor("RSPO1")
        self.CITED1_secretor = self.get_field_secretor("CITED1")
        self.WNT1_secretor = self.get_field_secretor("WNT1")
        self.FGF8_secretor = self.get_field_secretor("FGF8")
        self.WNT4_secretor = self.get_field_secretor("WNT4")

    @staticmethod
    def field_sum(field):
        dim = field.getDim()
        total = 0.0
        for x in range(dim.x):
            for y in range(dim.y):
                for z in range(dim.z):
                    total += float(field[x, y, z])
        return total
    @staticmethod
    def field_max(field):
        dim = field.getDim()

        maximum = float("-inf")

        for x in range(dim.x):
            for y in range(dim.y):
                for z in range(dim.z):
                    value = float(field[x, y, z])

                    if value > maximum:
                        maximum = value
        return maximum

    def step(self, mcs):

        self.current_mcs = mcs

        self.revert_NPCELLS_outside_region(mcs)

        if mcs % 50 == 0:
            self.secrete_FGF8_WNT4(mcs)

        if mcs % 50 == 0:
            self.monitor_NPCELLs(mcs)
        
        
        # =====================================================
        # CITED1 -> RSPO1 -> WNT1 ACTIVATION
        # =====================================================

        total_CITED1 = self.field_sum(self.field.CITED1)
        total_RSPO1 = self.field_sum(self.field.RSPO1)

        # -----------------------------------------------------
        # STAGE 1: CITED1 PRODUCTION
        # -----------------------------------------------------

        if mcs >= self.CITED1_START_MCS:

            # Stop CITED1 production when its upper threshold
            # is reached.
            if (self.CITED1_SECRETION_ACTIVE
                    and total_CITED1 >= self.CITED1_HIGH_THRESHOLD):

                self.CITED1_SECRETION_ACTIVE = False

                print(
                    f"MCS {mcs}: CITED1 reached upper threshold "
                    f"({total_CITED1:.2f}). "
                    "CITED1 production stopped."
                )

            # Once CITED1 has stopped being produced, wait until
            # its concentration falls to the lower threshold.
            if (not self.CITED1_SECRETION_ACTIVE
                    and not self.RSPO1_TRIGGERED
                    and total_CITED1 <= self.CITED1_LOW_THRESHOLD):

                self.RSPO1_SECRETION_ACTIVE = True
                self.RSPO1_TRIGGERED = True

                print(
                    f"MCS {mcs}: CITED1 reached lower threshold "
                    f"({total_CITED1:.2f}). "
                    "RSPO1 production activated."
                )

            # Continue CITED1 production only while active.
            if self.CITED1_SECRETION_ACTIVE:

                for cell in self.cell_list_by_type(self.CM):

                    self.CITED1_secretor.secreteOutsideCellAtBoundary(
                        cell,
                        self.CITED1_SECRETION_RATE
                    )


        # -----------------------------------------------------
        # STAGE 2: RSPO1 PRODUCTION
        # -----------------------------------------------------

        if self.RSPO1_SECRETION_ACTIVE:

            for cell in self.cell_list_by_type(self.CM):

                self.RSPO1_secretor.secreteOutsideCellAtBoundary(
                    cell,
                    self.RSPO1_SECRETION_RATE
                )

            total_RSPO1 = self.field_sum(self.field.RSPO1)

            # Stop RSPO1 and activate WNT1 at its upper threshold.
            if total_RSPO1 >= self.RSPO1_HIGH_THRESHOLD:

                self.RSPO1_SECRETION_ACTIVE = False
                self.WNT1_ACTIVE = True

                print(
                    f"MCS {mcs}: RSPO1 reached upper threshold "
                    f"({total_RSPO1:.2f}). "
                    "RSPO1 production stopped; WNT1 activated."
                )


        # -----------------------------------------------------
        # MONITOR CITED1 AND RSPO1
        # -----------------------------------------------------

        if mcs % 50 == 0:

            print(
                f"MCS {mcs}: "
                f"Total CITED1={total_CITED1:.2f}, "
                f"Total RSPO1={total_RSPO1:.2f}"
            )

    
        
        # WNT1 PRODUCTION, LIMIT CHECK AND DIFFERENTIATION
        if self.WNT1_ACTIVE and not self.stop_WNT1:
            
            # Secrete WNT1
            self.secrete_WNT1()

            # Calculate total WNT1 after secretion
            total_WNT1 = self.field_sum(self.field.WNT1)

            # Print only once every 10 MCS
            if mcs % 10 == 0:
                print(f"MCS {mcs}: Total WNT1={total_WNT1:.2f}")

            if not self.stop_NPCELL_DIFFERENTIATION:
                self.differentiate_CM_cells()

        # Stop WNT1 production and differentiation at the limit
            if total_WNT1 >= self.WNT1_TOTAL_LIMIT:

                self.stop_WNT1 = True
                self.stop_NPCELL_DIFFERENTIATION = True

                # Stop RSPO1 production as well
                self.RSPO1_SECRETION_ACTIVE = False

                self.WNT1_LIMIT_REACHED = True
                self.WNT1_LIMIT_MCS = mcs

                print(
                    f"MCS {mcs}: WNT1 limit reached "
                    f"({total_WNT1:.2f}). "
                    "Stopping WNT1, RSPO1 production "
                    "and further NPCELL differentiation.")

                print(
                f"WNT9B production scheduled for MCS "
                f"{mcs + self.WNT9B_DELAY}.")

            # Differentiate only while WNT1 remains below its limit
            

            # -------- DELAYED WNT9B ACTIVATION --------
        if (self.WNT1_LIMIT_REACHED and not self.WNT9B_SECRETION_ACTIVE and mcs >= self.WNT1_LIMIT_MCS + self.WNT9B_DELAY):

                self.WNT9B_SECRETION_ACTIVE = True
                print(f"MCS {mcs}: Starting WNT9B production.")


            # -------- WNT9B SECRETION --------

        if self.WNT9B_SECRETION_ACTIVE:
            # Uniform WNT9B secretion from the entire UB epithelium
            for cell in self.cell_list_by_type(self.WALL):
                if 40 <= cell.xCOM <= 60 and 40 <= cell.yCOM <= 45:
                    self.WNT9B_secretor.secreteInsideCell(cell, self.WNT9B_SECRETION_RATE)
        total_WNT9B = self.field_sum(self.field.WNT9B)
            # Print only once every 10 MCS
        if mcs % 10 == 0:
                print(f"MCS {mcs}: Total WNT9B={total_WNT9B:.2f}")
        if mcs % 50 == 0:
                self.logger.snapshot(self, mcs)

    
    def secrete_WNT1(self):
        
        for cell in self.cell_list_by_type(self.WALL):
            if (20 <= cell.xCOM <= 30 or 70 <= cell.xCOM <= 80) and \
                50 <= cell.yCOM <= 55:
                self.WNT1_secretor.secreteOutsideCellAtBoundary(
                    cell, self.WNT1_SECRETION_RATE)


    def differentiate_CM_cells(self):
        WNT1_field = self.field.WNT1
        dim = WNT1_field.getDim()

        differentiated = 0

        # Check every CM cell for local WNT1 concentration
        for cell in list(self.cell_list_by_type(self.CM)):
            x = max(0, min(int(round(cell.xCOM)), dim.x - 1))
            y = max(0, min(int(round(cell.yCOM)), dim.y - 1))
            z = max(0, min(int(round(cell.zCOM)), dim.z - 1))

            local_WNT1 = float(WNT1_field[x, y, z])

            # Differentiate every CM cell exposed to sufficient WNT1
            if local_WNT1 >= self.WNT1_DIFFERENTIATION_THRESHOLD:
                self.logger.transition(self, self.current_mcs, cell, "Differentiation")
                cell.type = self.NPCELLS
                differentiated += 1

        if differentiated > 0:
            print(
            f"NPCELL differentiation: {differentiated} CM cells differentiated. "
            f"Remaining CM={len(self.cell_list_by_type(self.CM))}, "
            f"NPCELL={len(self.cell_list_by_type(self.NPCELLS))}")

    def secrete_FGF8_WNT4(self, mcs):
        
        for cell in self.cell_list_by_type(self.NPCELLS):
            self.FGF8_secretor.secreteOutsideCellAtBoundary(
                cell, self.FGF8_SECRETION_RATE)

            self.WNT4_secretor.secreteOutsideCellAtBoundary(
                cell, self.WNT4_SECRETION_RATE)
            
        total_WNT4 = self.field_sum(self.field.WNT4)
        # Print only once every 10 MCS
        if mcs % 50 == 0:
            print(f"MCS {mcs}:Total WNT4={total_WNT4:.2f}")

        total_FGF8 = self.field_sum(self.field.FGF8)
        # Print only once every 10 MCS
        if mcs % 50 == 0:
            print(f"MCS {mcs}:Total FGF8={total_FGF8:.2f}")


    def monitor_NPCELLs(self, mcs):

        npcells = list(self.cell_list_by_type(self.NPCELLS))

        volumes = [cell.volume for cell in npcells]

        small_cells = sum(1 for v in volumes if v <= 3)
        normal_cells = sum(1 for v in volumes if v >= 6)

        source_x = 50.0
        source_y = 35.0

        distances = []

        for cell in npcells:
            dx = cell.xCOM - source_x
            dy = cell.yCOM - source_y

            distance = math.sqrt(dx**2 + dy**2)
            distances.append(distance)

    # -------- DISTANCE MONITORING --------

        if distances:
            mean_distance = sum(distances) / len(distances)

            print(
            f"MCS {mcs}: NPCELL mean distance from WNT9B source "
            f"= {mean_distance:.2f}")

        else:
            print(
            f"MCS {mcs}: No NPCELLs available for distance calculation.")

    # -------- VOLUME MONITORING --------

        if volumes:

            print(
            f"MCS {mcs}: "
            f"NPCELL count = {len(npcells)}, "
            f"mean volume = {sum(volumes)/len(volumes):.2f}, "
            f"minimum volume = {min(volumes)}, "
            f"maximum volume = {max(volumes)}")

            print(
            f"Cells with volume <=3 = {small_cells}, "
            f"cells with volume >=6 = {normal_cells}")

        else:

            print(
            f"MCS {mcs}: NPCELL count = 0. "
            f"All NPCELLs have disappeared.")

    def revert_NPCELLS_outside_region(self, mcs):

        # Start reversion only after MCS 10250
        if mcs < self.REVERSION_START_MCS:
            return

        reverted_count = 0

        for cell in self.cell_list_by_type(self.NPCELLS):

            # Obtain cell centre of mass
            x_com = cell.xCOM
            y_com = cell.yCOM

            # Check whether the cell is outside the permitted region
            outside_region = not (
                self.REGION_X_MIN <= x_com <= self.REGION_X_MAX
                and self.REGION_Y_MIN <= y_com <= self.REGION_Y_MAX
            )

            if outside_region:
                cell.type = self.CM
                reverted_count += 1

        if reverted_count > 0:
            print(
                f"MCS {mcs}: Reverted {reverted_count} NPCELL(s) "
                f"back to CM."
            )

    
            

class mitosisSteppable(MitosisSteppableBase):
    def __init__(self, frequency=1):
        MitosisSteppableBase.__init__(self, frequency)

        self.DIVISION_INTERVAL = 50
        self.DIVISION_FRACTION = 1.0
        self.MAX_DIVISIONS_PER_CHECK = 15

        self.CITED1_THRESHOLD = 10.0
        self.MIN_CELL_VOLUME = 6.0

    def start(self):
        self.logger = get_nephro_logger()
        self.current_mcs = 0
        self.division_concentrations = {}


    def step(self, mcs):

        self.current_mcs = mcs
        self.division_concentrations = {}

        if mcs == 0 or mcs % self.DIVISION_INTERVAL != 0:
            return


        RSPO1_field = self.field.RSPO1  # Retained only for logging
        cited1_field = self.field.CITED1
        dim = cited1_field.getDim()

        eligible_cells = []
        for cell in self.cell_list_by_type(self.CM):
            x = max(0, min(int(round(cell.xCOM)), dim.x - 1))
            y = max(0, min(int(round(cell.yCOM)), dim.y - 1))
            z = max(0, min(int(round(cell.zCOM)), dim.z - 1))

            RSPO1 = float(RSPO1_field[x, y, z])
            cited1 = float(cited1_field[x, y, z])

            # Mitosis depends on CITED1 only, plus minimum cell volume.
            if (
                cited1 >= self.CITED1_THRESHOLD
                and cell.volume >= self.MIN_CELL_VOLUME
            ):
                self.division_concentrations[cell.id] = (RSPO1, cited1)
                eligible_cells.append(cell)

        if not eligible_cells:
            print(
                f"MCS {mcs}: No eligible CM cells. "
                f"CM count={len(self.cell_list_by_type(self.CM))} "
                f"NP count={len(self.cell_list_by_type(self.NPCELLS))}"
            )
            return

        n_divide = int(math.ceil(
            len(eligible_cells) * self.DIVISION_FRACTION
        ))
        n_divide = min(
            n_divide, self.MAX_DIVISIONS_PER_CHECK, len(eligible_cells)
        )
        selected_cells = random.sample(eligible_cells, n_divide)

        print(
            f"MCS {mcs}: {len(eligible_cells)} eligible CM cells; "
            f"attempting {n_divide} divisions."
        )

        # Divide only the randomly selected cells.
        for cell in selected_cells:
            self.divide_cell_random_orientation(cell)

        print(
            f"MCS {mcs}: CM={len(self.cell_list_by_type(self.CM))}, "
            f"WALL={len(self.cell_list_by_type(self.WALL))}, "
            f"BM={len(self.cell_list_by_type(self.BM))} "
            f"NP Cells={len(self.cell_list_by_type(self.NPCELLS))} "
        )

    def update_attributes(self):
        original_type = self.parent_cell.type
        original_target_volume = self.parent_cell.targetVolume
        original_lambda_volume = self.parent_cell.lambdaVolume

        self.clone_parent_2_child()

        self.parent_cell.type = original_type
        self.child_cell.type = original_type

        self.parent_cell.targetVolume = original_target_volume
        self.child_cell.targetVolume = original_target_volume

        self.parent_cell.lambdaVolume = original_lambda_volume
        self.child_cell.lambdaVolume = original_lambda_volume

        RSPO1, cited1 = self.division_concentrations.get(
            self.parent_cell.id, (None, None))

        self.logger.mitosis(
            self.current_mcs,
            self.parent_cell,
            self.child_cell,
            RSPO1,
            cited1
        )
