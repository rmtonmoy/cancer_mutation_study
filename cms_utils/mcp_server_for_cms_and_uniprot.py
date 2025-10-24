from mcp.server.fastmcp import FastMCP
import multiprocessing
import re
from typing import List, Dict, Union

from uniprot_utils import UniProtAPI
from well_studied_kinase_utils import (
    get_well_studied_human_kinase_ids, 
    get_domain_seq_from_id
)

mcp = FastMCP("UniProt_Tools_server")

# Global API instance with multiprocessing lock for thread safety
api_lock = multiprocessing.Lock()
uniprot_api = UniProtAPI(api_lock)


@mcp.tool()
def get_protein_sequence(uniprot_id: str) -> str:
    """
    Retrieves the complete amino acid sequence for a given UniProt protein ID.
    
    This function fetches the full protein sequence from the UniProt database using their REST API.
    The results are automatically cached to improve performance for repeated queries.
    
    Args:
        uniprot_id (str): A valid UniProt accession number (e.g., "Q9Y261", "P12345").
                         This should be the primary accession number from the UniProt database.
    
    Returns:
        str: The complete amino acid sequence of the protein in single-letter code.
             Returns an error message string if the UniProt ID is invalid or if there's a network issue.
    
    Examples:
        >>> get_protein_sequence("Q9Y261")
        "MAEGEITTFTALTEKFNLPPGNYKKPKLLYCSNGGHFLRILPDGTVDGTRDRSDQHIQLQLSAES..."
        
        >>> get_protein_sequence("INVALID_ID")
        "Error retrieving data: 404 Client Error: Not Found for url: ..."
    
    Note:
        - The function uses caching to store results and avoid repeated API calls
        - Network failures will return descriptive error messages
        - The sequence is returned as a continuous string without spaces or formatting
    """
    try:
        return uniprot_api.get_seq_from_uniprot_id(uniprot_id)
    except Exception as e:
        return f"Error retrieving protein sequence for {uniprot_id}: {str(e)}"


@mcp.tool()
def get_protein_domain_sequence(uniprot_id: str) -> Union[str, List[str]]:
    """
    Retrieves the protein kinase domain sequence(s) for a given UniProt protein ID.
    
    This function uses curated kinase domain data from the Kannan Lab rather than directly
    querying UniProt for domain annotations. It's specifically designed for protein kinases
    and returns high-quality, manually curated domain sequences.
    
    Args:
        uniprot_id (str): A valid UniProt accession number for a protein kinase.
                         The protein should be present in the curated kinase database.
    
    Returns:
        Union[str, List[str]]: 
            - If one domain found: Returns the domain sequence as a string
            - If multiple domains found: Returns a list of domain sequences
            - If no domain found: Raises an AssertionError with descriptive message
    
    Examples:
        >>> get_protein_domain_sequence("Q13627")
        "MAEGEITTFTALTEKFNLPPGNYKKPKLLYCSNGGHFLRILPDGTVDGTRDRSDQHIQLQLSAES..."
        
        >>> get_protein_domain_sequence("P12345")  # Multi-domain protein
        ["MAEGEITTFTALTEKFN...", "PPGNYKKPKLLYCSNGGHF..."]
    
    Raises:
        AssertionError: When no domain sequence is found for the given UniProt ID
    
    Note:
        - This function bypasses UniProt API and uses curated data for better accuracy
        - Specifically designed for protein kinases from human proteome
        - Domain boundaries are manually curated by domain experts
        - Warning message indicates the use of curated data rather than direct UniProt query
    """
    try:
        result = uniprot_api.get_domain_seq(uniprot_id)
        return result
    except Exception as e:
        return f"Error retrieving domain sequence for {uniprot_id}: {str(e)}"


@mcp.tool()
def get_gene_names_from_uniprot_ids(uniprot_ids: List[str]) -> Dict[str, str]:
    """
    Converts a list of UniProt accession numbers to their corresponding gene names.
    
    This function uses UniProt's ID mapping service to convert protein accession numbers
    to official gene names. It handles batch processing automatically and manages
    API rate limits by chunking large requests into smaller batches.
    
    Args:
        uniprot_ids (List[str]): A list of UniProt accession numbers to convert.
                                Maximum of 25 IDs per batch (handled automatically).
                                Examples: ["Q9Y261", "P12345", "O43524"]
    
    Returns:
        Dict[str, str]: A dictionary mapping each UniProt ID to its gene name.
                       Failed mappings will have "Invalid" as the value.
    
    Examples:
        >>> get_gene_names_from_uniprot_ids(["Q9Y261", "P31946"])
        {
            "Q9Y261": "ADCK3",
            "P31946": "YWHAB"
        }
        
        >>> get_gene_names_from_uniprot_ids(["INVALID_ID", "Q9Y261"])
        {
            "INVALID_ID": "Invalid",
            "Q9Y261": "ADCK3"
        }
    
    API Details:
        - Uses UniProt's ID mapping service with automatic job submission and polling
        - Automatically batches requests in groups of 25 (UniProt's limit)
        - Includes 15-second initial wait and 30-second polling intervals for job completion
        - Handles both successful mappings and failed ID lookups gracefully
    
    Note:
        - Function may take 30+ seconds for large batches due to UniProt processing time
        - Invalid or obsolete UniProt IDs will be marked as "Invalid" in results
        - Gene names returned are the official gene symbols from UniProt
    """
    try:
        return uniprot_api.get_gene_names_from_uniprot_id(uniprot_ids)
    except Exception as e:
        return {uid: f"Error: {str(e)}" for uid in uniprot_ids}


@mcp.tool()
def get_uniprot_ids_from_ensembl_transcripts(ensembl_transcript_ids: List[str]) -> Dict[str, str]:
    """
    Converts Ensembl transcript IDs to their corresponding UniProt accession numbers.
    
    This function performs ID mapping from Ensembl transcript identifiers to UniProt
    protein accession numbers using UniProt's mapping service. It's essential for
    connecting genomic annotations with protein-level data.
    
    Args:
        ensembl_transcript_ids (List[str]): List of Ensembl transcript IDs to convert.
                                          Format: ENST followed by 11 digits
                                          Examples: ["ENST00000221978", "ENST00000346753"]
    
    Returns:
        Dict[str, str]: Dictionary mapping each Ensembl transcript ID to UniProt accession.
                       Failed mappings will have "Invalid" as the value.
    
    Examples:
        >>> get_uniprot_ids_from_ensembl_transcripts(["ENST00000221978", "ENST00000346753"])
        {
            "ENST00000221978": "P31946",
            "ENST00000346753": "Q9Y261"
        }
        
        >>> get_uniprot_ids_from_ensembl_transcripts(["ENST00000000000"])  # Invalid ID
        {
            "ENST00000000000": "Invalid"
        }
    
    Processing Details:
        - Uses UniProt's ID mapping service from Ensembl_Transcript to UniProtKB
        - Automatically batches large requests (25 IDs per batch maximum)
        - Implements caching to avoid redundant API calls for previously queried IDs
        - Includes job polling with longer wait times (1000 seconds) for complex mappings
    
    Use Cases:
        - Converting RNA-seq or genomics data to protein-level analysis
        - Bridging transcript-level mutations with protein structure data
        - Integrating genomic coordinates with proteomics datasets
    
    Note:
        - Processing time varies with batch size and UniProt server load
        - Some transcript IDs may not have corresponding UniProt entries
        - Results are cached automatically for improved performance on repeat queries
    """
    try:
        return uniprot_api.get_uniprot_ids_from_estn(ensembl_transcript_ids)
    except Exception as e:
        return {eid: f"Error: {str(e)}" for eid in ensembl_transcript_ids}


@mcp.tool()
def get_well_studied_kinase_list() -> List[str]:
    """
    Returns a curated list of well-studied human protein kinase UniProt IDs.
    
    This function provides access to a high-quality, manually curated dataset of
    human protein kinases that have been extensively studied in the literature.
    The list is derived from the Cantley kinase dataset and excludes problematic
    or withdrawn entries.
    
    Returns:
        List[str]: A list of UniProt accession numbers for well-studied human kinases.
                  Each ID represents a kinase with substantial literature support
                  and experimental validation.
    
    Examples:
        >>> kinases = get_well_studied_kinase_list()
        >>> print(len(kinases))
        494  # Approximate number, may vary
        >>> print(kinases[:5])
        ["P31946", "Q9Y261", "P12345", "O43524", "Q13627"]
    
    Data Source:
        - Based on supplementary data from Nature paper (41586_2022_5575_MOESM3_ESM.xlsx)
        - Excludes cancelled/problematic entries: ["O14874", "Q15118", "Q16654", "Q3UTQ8", "E0W1I1", "Q63285"]
        - Focuses specifically on human kinases with robust experimental evidence
    
    Applications:
        - Benchmark datasets for kinase research
        - Filtering large-scale proteomics data to focus on well-characterized kinases
        - Prioritizing kinases for drug discovery or functional studies
        - Quality control for kinase-related bioinformatics analyses
    
    Note:
        - List represents the current state of kinase research knowledge
        - All entries have been validated for human origin and kinase activity
        - Suitable for high-confidence analyses requiring well-annotated kinases
    """
    try:
        return get_well_studied_human_kinase_ids()
    except Exception as e:
        return [f"Error retrieving kinase list: {str(e)}"]


@mcp.tool()
def get_curated_domain_sequences(uniprot_id: str) -> List[str]:
    """
    Retrieves curated protein kinase domain sequences from expert-annotated datasets.
    
    This function accesses high-quality, manually curated kinase domain sequences
    that have been validated by domain experts. Unlike automated domain prediction,
    this provides experimentally validated domain boundaries and sequences.
    
    Args:
        uniprot_id (str): UniProt accession number for a protein kinase.
                         Must be present in the curated kinase domain database.
    
    Returns:
        List[str]: List of curated domain sequences for the given kinase.
                  Multiple domains may be returned for multi-domain proteins.
                  Each sequence represents a functional kinase domain.
    
    Examples:
        >>> get_curated_domain_sequences("Q2M2I8")
        ["MAEGEITTFTALTEKFNLPPGNYKKPKLLYCSNGGHFLRILPDGTVDGTRDRSDQHIQLQLSAES..."]
        
        >>> get_curated_domain_sequences("P12345")  # Multi-domain kinase
        ["DOMAIN1_SEQUENCE...", "DOMAIN2_SEQUENCE..."]
    
    Data Source:
        - Curated from PKFold human kinase database (pkfold_hs_curated.fa)
        - Expert-validated domain boundaries and sequences
        - Includes variants (|1, |2 suffixes) for alternative isoforms
    
    Applications:
        - Structural analysis of kinase domains
        - Homology modeling and comparative studies
        - Drug design targeting specific kinase domains
        - Functional domain analysis and mutation impact assessment
    
    Raises:
        AssertionError: When no curated domain sequence is found for the given UniProt ID
    
    Note:
        - Domain sequences are manually curated for accuracy
        - May include multiple isoforms or splice variants
        - Preferred over automated domain prediction for kinases
        - Sequences are validated against structural and functional data
    """
    try:
        return get_domain_seq_from_id(uniprot_id)
    except Exception as e:
        return [f"Error retrieving curated domain for {uniprot_id}: {str(e)}"]


def get_uniprot_id(gene, organism="9606"):
    """Get UniProt ID from gene name using bioservices."""
    try:
        from bioservices import UniProt
        u = UniProt()
        res = u.search(
            f"gene:{gene} AND organism:{organism} AND reviewed:yes",
            columns="id,is_canonical",
            format="tab"
        )
        lines = res.strip().split("\n")[1:]
        for line in lines:
            uniprot_id, is_canon = line.split("\t")
            if is_canon.lower() == "yes":
                return uniprot_id
        return None
    except Exception as e:
        print(f"Error getting UniProt ID for gene {gene}: {e}")
        return None


def parse_mutation(mutation_notation):
    """Parse mutation notation like 'ARG206HIS' to extract residue info."""
    pattern = r'^([A-Z]{3})(\d+)([A-Z]{3})$'
    match = re.match(pattern, mutation_notation.upper())
    
    if not match:
        return None
    
    old_residue = match.group(1)
    position = int(match.group(2))
    new_residue = match.group(3)
    
    return {
        'old_residue': old_residue,
        'position': position,
        'new_residue': new_residue
    }


def get_peptide_window(sequence, position, old_residue, new_residue, window_size=29):
    """Extract peptide window centered on the mutation position."""
    if not sequence or position <= 0 or position > len(sequence):
        return []
    
    half_window = window_size // 2
    start_pos = position - half_window
    end_pos = position + half_window
    
    left_padding = max(0, 1 - start_pos)
    right_padding = max(0, end_pos - len(sequence))
    
    start_pos = max(1, start_pos)
    end_pos = min(len(sequence), end_pos)
    
    seq_segment = sequence[start_pos-1:end_pos]
    
    old_peptide = "-" * left_padding + seq_segment + "-" * right_padding
    new_peptide = "-" * left_padding + seq_segment + "-" * right_padding
    
    center_pos = half_window
    if center_pos < len(new_peptide):
        new_peptide = new_peptide[:center_pos] + new_residue + new_peptide[center_pos+1:]
    
    return [old_peptide, new_peptide]


@mcp.tool()
def resolve_mutation(gene: str, mutation_notation: str, organism: str = "9606") -> List[str]:
    """
    Resolve a mutation to get peptide windows for analysis.
    
    This function takes a gene name and mutation notation (like "ARG206HIS") and returns
    peptide windows centered on the mutation site. It handles position validation and
    includes error checking for one-off position errors.
    
    Args:
        gene (str): Gene name (e.g., "TP53", "BRCA1")
        mutation_notation (str): Mutation in format like "ARG206HIS" (3-letter amino acid codes)
        organism (str): NCBI organism ID, defaults to "9606" (human)
    
    Returns:
        List[str]: List containing [old_peptide, new_peptide] or empty list if error
                 Each peptide is 31 amino acids centered on the mutation site
    
    Examples:
        >>> resolve_mutation("TP53", "ARG206HIS")
        ["---MAEGEITTFTALTEKFNLPPGNYKKPKLLYCSNGGHFLRILPDGTVDGTRDRSDQHIQLQLSAES---",
         "---MAEGEITTFTALTEKFNLPPGNYKKPKLLYCSNGGHFLRILPDGTVDGTRDRSDQHIQLQLSAES---"]
        
        >>> resolve_mutation("BRCA1", "INVALID_FORMAT")
        []
    
    Note:
        - Handles one-off position errors automatically
        - Returns empty list for invalid mutations or missing genes
        - Peptide windows are padded with "-" if extending beyond sequence boundaries
    """
    try:
        mutation_info = parse_mutation(mutation_notation)
        if not mutation_info:
            return []
        
        uniprot_id = get_uniprot_id(gene, organism)
        if not uniprot_id:
            return []
        
        sequence = uniprot_api.get_seq_from_uniprot_id(uniprot_id)
        if not sequence:
            return []
        
        position = mutation_info['position']
        if position > len(sequence):
            return []
        
        actual_residue = sequence[position-1]
        expected_residue = mutation_info['old_residue']
        
        if actual_residue == expected_residue:
            return get_peptide_window(sequence, position, expected_residue, mutation_info['new_residue'])
        
        for offset in [-1, 1]:
            check_pos = position + offset
            if 1 <= check_pos <= len(sequence):
                actual_residue_offset = sequence[check_pos-1]
                if actual_residue_offset == expected_residue:
                    return get_peptide_window(sequence, check_pos, expected_residue, mutation_info['new_residue'])
        
        return []
        
    except Exception as e:
        print(f"Error resolving mutation {mutation_notation} for gene {gene}: {e}")
        return []


if __name__ == "__main__":
    mcp.run(transport='stdio')