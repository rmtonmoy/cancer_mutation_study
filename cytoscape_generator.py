from main import  inspect_change_in_substrate_specificity
import pickle
from cms_utils.cytoscape_util import cyto_graph     #Importing the class
from cms_utils import uniprot_utils
import multiprocessing

data_path = '/scratch/rm54254/BioInfo/phosformer/cancer_mutation_study/data/cmc_export.tsv'
#data_path = '/scratch/rm54254/BioInfo/phosformer/cancer_mutation_study/data/sample.tsv'

cyto_output_path = '/scratch/rm54254/BioInfo/phosformer/cancer_mutation_study/results/cytoscape'

# Show logo
polygon = [(0, .5), (.2, .5), (.2, 1), (0, 1)]


def inside(point, polygon):
    """
    Determines if a point is inside a polygon using the Ray Casting algorithm.
    Corrects for cases where the ray intersects a polygon vertex.

    Parameters:
    - point: Tuple (x, y) representing the point.
    - polygon: List of tuples [(x1, y1), (x2, y2), ..., (xn, yn)] defining the polygon.

    Returns:
    - True if the point is inside the polygon, False otherwise.
    """
    x, y = point
    n = len(polygon)
    inside = False

    for i in range(n):
        x1, y1 = polygon[i]
        x2, y2 = polygon[(i + 1) % n]  # Next vertex (loops back to first vertex at the end)

        # Ensure y1 is always the lower y-value to avoid counting a vertex twice
        if y1 > y2:
            x1, y1, x2, y2 = x2, y2, x1, y1

        # Check if the point's y-coordinate is within the edge's y-range
        if y1 <= y < y2:  # Strictly less than y2 to avoid vertex double counting
            # Compute intersection x-coordinate
            intersect_x = x1 + (y - y1) * (x2 - x1) / (y2 - y1)

            if x < intersect_x:  # Point is to the left of the intersection
                inside = not inside  # Toggle inside status

    return inside


if __name__ == "__main__":

    api = uniprot_utils.UniProtAPI(multiprocessing.Lock())    
    kinase_id = "Q00534" # CDK6
    domain_number = 0

    graph, substrate_old, prediction_old, substrate_new, prediction_new , uniprot_ids = inspect_change_in_substrate_specificity(kinase_id, domain_number, data_path, "Pathogenic")
    g_old, g_new, g_change = cyto_graph(), cyto_graph(), cyto_graph()


    in_poly_uni_ids = []
    for index in range(0, len(substrate_old)):
        (x,y) = (prediction_old[index], prediction_new[index])
        
        if inside((x,y), polygon):
            uni_id = uniprot_ids[index]
            in_poly_uni_ids.append(uni_id)

    # Get gene names
    gene_name_generator = api.get_gene_names_from_uniprot_id(list(set(in_poly_uni_ids)))
    #northwest_gene_name_generator = {'Q09428': 'ABCC8', 'Q6ZSB9': 'ZBTB49', 'Q96JK4': 'HHIPL1', 'Q9UIF8': 'BAZ2B', 'Q2M1Z3': 'ARHGAP31', 'Q13753': 'LAMC2', 'P50990': 'CCT8', 'P59817': 'ZNF280A', 'Q8TD16': 'BICD2', 'Q8N7U6': 'EFHB', 'P10632': 'CYP2C8', 'Q9HCM1': 'RESF1', 'P26045': 'PTPN3', 'Q15058': 'KIF14', 'Q9H0B3': 'IQCN', 'Q8NGK3': 'OR52K2', 'Q9P2T0': 'SPMAP2', 'Q9Y2I1': 'NISCH', 'B0I1T2': 'MYO1G', 'Q16825': 'PTPN21', 'Q5VTJ3': 'KLHDC7A', 'Q9NR09': 'BIRC6', 'E9PKD4': 'NPIPA5', 'Q9HCI5': 'MAGEE1', 'Q8TBZ8': 'ZNF564', 'Q96RL7': 'VPS13A', 'P24347': 'MMP11', 'Q8TCN5': 'ZNF507', 'Q14676': 'MDC1', 'Q9NYQ8': 'FAT2', 'P09848': 'LCT', 'Q5VTH9': 'DNAI4', 'Q14191': 'WRN', 'Q8N6D2': 'RNF182', 'P46940': 'IQGAP1', 'Q6XUX3': 'DSTYK', 'Q9P2M7': 'CGN', 'Q14494': 'NFE2L1', 'Q8TD19': 'NEK9', 'Q5TB80': 'CEP162', 'Q9NR97': 'TLR8', 'Q6UWI2': 'PARM1', 'P30291': 'WEE1', 'Q32MZ4': 'LRRFIP1', 'Q8WW52': 'FAM151A', 'O14775': 'GNB5', 'Q96CA5': 'BIRC7', 'Q9H4A3': 'WNK1', 'P04085': 'PDGFA', 'Q9UQ05': 'KCNH4', 'Q13255': 'GRM1', 'Q86XA0': 'METTL23', 'P04035': 'HMGCR', 'Q9BSK4': 'FEM1A', 'O75496': 'GMNN', 'P78426': 'NKX6-1', 'Q69YQ0': 'SPECC1L', 'O75525': 'KHDRBS3', 'Q92830': 'KAT2A', 'P20929': 'NEB', 'D6RJB6': 'USP17L20', 'Q9Y2V0': 'CDIN1', 'Q9UQB3': 'CTNND2', 'Q9H4D0': 'CLSTN2', 'P22894': 'MMP8', 'Q9Y2X9': 'ZNF281', 'Q8IYX7': 'SAXO1', 'O94813': 'SLIT2', 'Q8TCB0': 'IFI44', 'P42772': 'CDKN2B', 'Q9P260': 'RELCH', 'Q7Z5A7': 'TAFA5', 'E9PAT1': 'PPP1R14D', 'Q96KW9': 'SPACA7', 'Q5TDP6': 'LGSN', 'Q9Y619': 'SLC25A15', 'P16403': 'H1-2', 'Q9P2H0': 'CEP126', 'Q6EMB2': 'TTLL5', 'Q7L311': 'ARMCX2', 'Q9ULI1': 'NWD2', 'P09012': 'SNRPA', 'D6R9N7': 'USP17L18', 'A0A499FJ16': 'TNK2', 'Q8NGY2': 'OR6K2', 'P22304': 'IDS', 'O60673': 'REV3L', 'C9JVI0': 'USP17L11', 'Q5TIA1': 'MEI1', 'P08217': 'CELA2A', 'Q9NQG6': 'MIEF1', 'Q63HQ2': 'EGFLAM', 'Q8NEJ9': 'NGDN', 'O15457': 'MSH4', 'Q92673': 'SORL1', 'O14921': 'RGS13', 'Q9Y275': 'TNFSF13B', 'Q0WX57': 'USP17L26', 'D6RA61': 'USP17L22', 'P02545': 'LMNA', 'Q9P202': 'WHRN', 'Q9H252': 'KCNH6', 'P28749': 'RBL1', 'P60484': 'PTEN', 'Q9P109': 'GCNT4', 'P02812': 'PRB2', 'P47755': 'CAPZA2', 'Q8NHQ8': 'RASSF8', 'P07199': 'CENPB', 'P29274': 'ADORA2A', 'P33764': 'S100A3', 'Q96L34': 'MARK4', 'Q6ZQN7': 'SLCO4C1', 'Q49AJ0': 'FAM135B', 'Q9H8E8': 'KAT14', 'Q03924': 'ZNF117', 'Q9UPX0': 'IGSF9B', 'Q9NRW1': 'RAB6B', 'Q9P2B4': 'CTTNBP2NL', 'P42338': 'PIK3CB', 'P16070': 'CD44', 'Q5VU65': 'NUP210L', 'Q8NH93': 'OR1L3', 'Q5HYJ3': 'FAM76B', 'O43312': 'MTSS1', 'Q8TE67': 'EPS8L3', 'P33032': 'MC5R', 'Q8TE60': 'ADAMTS18', 'C9JPN9': 'USP17L12', 'Q5KU26': 'COLEC12', 'A0A2I3JL00': 'MFSD2B', 'O15371': 'EIF3D', 'Q9UQR1': 'ZNF148', 'Q9Y5I3': 'PCDHA1', 'Q96DN6': 'MBD6', 'Q8N428': 'GALNT16', 'Q9H4Z2': 'ZNF335', 'Q9BWX5': 'GATA5', 'Q15149': 'PLEC', 'Q8NG92': 'OR13H1', 'P31415': 'CASQ1', 'Q86T65': 'DAAM2', 'Q8IZW8': 'TNS4', 'Q9UHB7': 'AFF4', 'Q6PK81': 'ZNF773', 'Q9NRC6': 'SPTBN5', 'Q15726': 'KISS1', 'Q685J3': 'MUC17', 'O15018': 'PDZD2', 'Q9P265': 'DIP2B', 'Q8NGM8': 'OR6M1', 'O43451': 'MGAM', 'P57057': 'SLC37A1', 'Q96JB1': 'DNAH8', 'P51587': 'BRCA2', 'Q9P1Y6': 'PHRF1', 'Q8IZF6': 'ADGRG4', 'P60568': 'IL2', 'A8MQ07': 'RAPGEF5', 'O95279': 'KCNK5', 'Q5TB30': 'DEPDC1', 'C9JQJ2': 'TTN', 'Q5T0W9': 'FAM83B', 'P55196': 'AFDN', 'Q86UU5': 'GGN', 'Q13520': 'AQP6', 'Q6R6M4': 'USP17L2', 'Q8NFH5': 'NUP35', 'Q8NGN0': 'OR4D5', 'Q9H7R5': 'ZNF665', 'Q8NDX6': 'ZNF740', 'A1L0T0': 'ILVBL', 'Q8WTR4': 'GDPD5', 'Q8WXI7': 'MUC16', 'P14649': 'MYL6B', 'O15553': 'MEFV', 'O15550': 'KDM6A', 'Q9BZL6': 'PRKD2', 'Q92574': 'TSC1', 'Q86YD1': 'PTOV1', 'A6ND48': 'OR14I1', 'O75147': 'OBSL1', 'Q96PK6': 'RBM14', 'Q96T58': 'SPEN', 'Q8NGZ2': 'OR14K1', 'O95071': 'UBR5', 'Q8IWF2': 'FOXRED2', 'O60290': 'ZNF862', 'E9PEI6': 'MUCL3', 'P35354': 'PTGS2', 'Q1W6H9': 'FAM110C', 'Q9Y4F5': 'CEP170B', 'Q8IUC6': 'TICAM1', 'Q8IXM7': 'CIMAP1C', 'D6RBM5': 'USP17L23', 'Q9Y3M2': 'CBY1', 'Q9Y2H6': 'FNDC3A', 'Q5HY64': 'FAM47C', 'P03915': 'MT-ND5', 'Q9Y6K1': 'DNMT3A', 'O15055': 'PER2', 'O43313': 'ATMIN', 'D6RBQ6': 'USP17L17', 'D3DX48': 'MPP2', 'Q9UN79': 'SOX13', 'O60663': 'LMX1B', 'C9J2P7': 'USP17L15', 'P21860': 'ERBB3', 'O14782': 'KIF3C', 'Q8NAV2': 'C8orf58', 'A8MUK1': 'USP17L5', 'Q9BXS6': 'NUSAP1', 'Q9UKV5': 'AMFR', 'Q8TBB6': 'SLC7A14', 'P59540': 'TAS2R46', 'Q6YHK3': 'CD109', 'P43657': 'LPAR6', 'Q8TE73': 'DNAH5', 'Q9NUC0': 'SERTAD4', 'Q8N7X1': 'RBMXL3', 'Q6W4X9': 'MUC6', 'O14686': 'KMT2D', 'A6QL64': 'ANKRD36', 'Q96FH0': 'BORCS8', 'E9PDY6': 'MUC4', 'Q9NUQ8': 'ABCF3', 'A1L4H1': 'SSC5D', 'Q8NB66': 'UNC13C', 'P48167': 'GLRB', 'Q9Y3Q4': 'HCN4', 'O94989': 'ARHGEF15', 'Q9Y5Q0': 'FADS3', 'D6R901': 'USP17L21', 'Q8NE18': 'NSUN7', 'P42345': 'MTOR', 'Q6ZW13': 'C16orf86', 'D6RCP7': 'USP17L19', 'P52701': 'MSH6', 'P51993': 'FUT6', 'Q13315': 'ATM', 'O94952': 'FBXO21', 'Q7Z2W4': 'ZC3HAV1'}
    #southeast_gene_name_generator = {'Q14814': 'MEF2D', 'Q5T1R4': 'HIVEP3', 'O75334': 'PPFIA2', 'Q9UGU0': 'TCF20', 'O14522': 'PTPRT', 'P06400': 'RB1', 'Q2WGJ9': 'FER1L6', 'Q92576': 'PHF3', 'A8MTZ7': 'C12orf71', 'P46781': 'RPS9', 'Q9NYZ3': 'GTSE1', 'Q9UBI4': 'STOML1', 'P34820': 'BMP8B', 'O95747': 'OXSR1', 'Q9UQ35': 'SRRM2', 'Q14157': 'UBAP2L', 'Q8NCQ7': 'PROCA1', 'Q86WI1': 'PKHD1L1', 'Q9NUY8': 'TBC1D23', 'Q99961': 'SH3GL1', 'Q66K64': 'DCAF15', 'O00592': 'PODXL', 'O60762': 'DPM1', 'Q8IWK6': 'ADGRA3', 'Q8N8Q3': 'ENDOV', 'Q93084': 'ATP2A3', 'Q6ZNC4': 'ZNF704', 'Q15517': 'CDSN', 'Q9BQ89': 'FAM110A', 'C9JQJ2': 'TTN', 'P35579': 'MYH9', 'Q9H0H3': 'KLHL25', 'Q8WXI7': 'MUC16', 'A6NJU9': 'NPIPB13', 'P22004': 'BMP6', 'Q08AN1': 'ZNF616', 'O95714': 'HERC2', 'Q96LK8': 'SPATA32', 'P80108': 'GPLD1', 'Q9UPX6': 'MINAR1', 'Q5JU69': 'TOR2A', 'Q15596': 'NCOA2', 'Q5TCY1': 'TTBK1', 'Q12955': 'ANK3', 'P0C1S8': 'WEE2', 'A0PJW8': 'DAPL1', 'Q7Z2D5': 'PLPPR4', 'Q659C4': 'LARP1B', 'O60216': 'RAD21', 'Q9Y2T6': 'GPR55', 'K7EMI3': 'Invalid', 'Q5T200': 'ZC3H13', 'Q53TS8': 'C2CD6', 'Q14686': 'NCOA6', 'Q496J9': 'SV2C', 'Q9H0B3': 'IQCN', 'Q8TB72': 'PUM2', 'Q5T8A7': 'PPP1R26', 'P53814': 'SMTN', 'Q9BR39': 'JPH2', 'O15075': 'DCLK1', 'Q8NFU7': 'TET1', 'Q9UKV8': 'AGO2', 'P42694': 'HELZ', 'Q9NTI2': 'ATP8A2', 'Q1HG43': 'DUOXA1', 'Q8IXK2': 'GALNT12', 'Q6NXR4': 'TTI2', 'Q86UR5': 'RIMS1', 'Q9Y5E5': 'PCDHB4', 'O75525': 'KHDRBS3', 'Q8WXX7': 'AUTS2', 'Q9NR09': 'BIRC6', 'Q9NRL2': 'BAZ1A', 'O75173': 'ADAMTS4', 'Q5JRC9': 'FAM47A', 'Q7Z6J9': 'TSEN54', 'B1ANS9': 'WDR64', 'Q9UI17': 'DMGDH', 'P12259': 'F5', 'P47870': 'GABRB2', 'P26358': 'DNMT1', 'Q5VWX1': 'KHDRBS2', 'Q9BRD0': 'BUD13', 'Q8TDD1': 'DDX54', 'Q15878': 'CACNA1E', 'Q8NA72': 'POC5', 'Q8TDX9': 'PKD1L1', 'Q96RW7': 'HMCN1', 'Q9BU76': 'MMTAG2', 'Q9NT22': 'EMILIN3', 'Q8N5S9': 'CAMKK1', 'Q9HC84': 'MUC5B', 'Q9P2S2': 'NRXN2', 'O95831': 'AIFM1', 'Q9P2E7': 'PCDH10', 'O15047': 'SETD1A', 'Q5VT97': 'SYDE2', 'Q9BZW4': 'TM6SF2', 'Q9Y5I2': 'PCDHA10', 'O95180': 'CACNA1H', 'Q71F56': 'MED13L', 'Q9H3Q3': 'GAL3ST2', 'Q8NBB4': 'ZSCAN1', 'Q8IZC6': 'COL27A1', 'P46199': 'MTIF2', 'O00268': 'TAF4', 'Q9BYE9': 'CDHR2', 'Q6P4F7': 'ARHGAP11A', 'O60732': 'MAGEC1', 'A8MRT5': 'NPIPB5', 'Q5SW79': 'CEP170', 'Q5T2T1': 'MPP7', 'P59095': 'STARD6', 'Q8NC01': 'CLEC1A', 'Q9BUU2': 'METTL22', 'Q8IVL8': 'CPO', 'O94851': 'MICAL2', 'Q9BWF3': 'RBM4', 'P04275': 'VWF', 'P29320': 'EPHA3', 'Q5VZ46': 'KIAA1614', 'Q9Y6H5': 'SNCAIP', 'Q86SP6': 'GPR149', 'Q8NBF1': 'GLIS1', 'P23443': 'RPS6KB1', 'A2RU30': 'TESPA1', 'Q4ZG55': 'GREB1', 'Q99459': 'CDC5L', 'P61978': 'HNRNPK', 'Q8NCJ5': 'SPRYD3', 'E5RHQ5': 'NPIPB11', 'Q6P050': 'FBXL22', 'Q96T58': 'SPEN', 'O75717': 'WDHD1', 'Q96AV8': 'E2F7', 'O95628': 'CNOT4', 'Q13535': 'ATR', 'Q01955': 'COL4A3', 'Q8WY41': 'NANOS1', 'Q6NV75': 'GPR153', 'Q5JVS0': 'HABP4', 'Q6VY07': 'PACS1', 'Q7Z5J4': 'RAI1', 'Q9Y6Y0': 'IVNS1ABP', 'Q8NA70': 'FAM47B', 'O43525': 'KCNQ3', 'O60318': 'MCM3AP', 'Q99795': 'GPA33', 'A0A384DVL8': 'DSCAML1', 'P56715': 'RP1', 'A6QL64': 'ANKRD36', 'Q9UP83': 'COG5', 'Q674X7': 'KAZN', 'P27987': 'ITPKB', 'Q9UGP4': 'LIMD1', 'O75325': 'LRRN2', 'A0A8J8YUR7': 'ABCC12', 'P19440': 'GGT1', 'Q9BRZ2': 'TRIM56', 'Q6ZRF8': 'RNF207', 'Q86YR7': 'MCF2L2', 'Q8NET4': 'RTL9', 'Q86YJ5': 'MARCHF9', 'Q9H2Y7': 'ZNF106', 'Q9UKN1': 'MUC12', 'Q8TF39': 'ZNF483', 'Q96KQ4': 'PPP1R13B', 'O14647': 'CHD2', 'P54296': 'MYOM2', 'P35663': 'CYLC1', 'Q9H910': 'JPT2', 'P08581': 'MET', 'Q8WXG6': 'MADD', 'Q96AC6': 'KIFC2', 'Q0VAA5': 'PLCXD2', 'Q9BQI7': 'PSD2', 'Q96JM3': 'CHAMP1'}
    #print(gene_name_generator)

    hit = 0
    for index in range(0, len(substrate_old)):
        (x,y) = (prediction_old[index], prediction_new[index])

        # To unify substrates
        protein = uniprot_ids[index]
        
        old_sub = substrate_old[index]
        new_sub = substrate_new[index]

        '''
        TH = 0.6
        if x > TH:
            g_old.add_edge(kinase_id, protein, x, old_sub)
        
        if y > TH:
            g_new.add_edge(kinase_id, protein, y, new_sub)
        '''
        # Please forgive me for the following line
        
        if inside((x,y), polygon):
            gene_name = "Invalid"
            if protein in gene_name_generator.keys():
                gene_name = gene_name_generator[protein]

            if gene_name == "Invalid":
                print("ALAS")
            else:
                g_change.add_edge("CDK6_HUMAN", gene_name, y,  old_sub + ">" + new_sub)
                hit = hit + 1
    
    print(f"Found {hit} relations")
    g_change.save_to_csv(f"{cyto_output_path}/change.csv")

    '''
    g_old.save_to_csv(f"{cyto_output_path}/old.csv")
    g_new.save_to_csv(f"{cyto_output_path}/new.csv")
    '''
    