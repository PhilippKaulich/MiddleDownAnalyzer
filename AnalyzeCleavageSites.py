# -*- coding: utf-8 -*-
"""
Created on Thu Oct 20 15:42:28 2022

@author: Philipp

Changelog
- v1.0.0 first release
- v1.0.1 minor bugfixes
- v1.0.2 include ambiguous subsequence proteoforms (can arise from multiple
            proteins) if proteins have the same potential cleavage site
- v1.0.3 visualization: added histograms to heatmap
- v2.0.0 added protein analysis
- v2.1.0 bugfixes: heatmap counting with pandas >= 3, IceLogo export,
            sequence coverage visualization; selectable enzyme specificity
- v2.2.0 sequence coverage as dataframe, removed unused functions
"""


import pandas as pd
from collections import Counter


import ReadFastaFile
from MyPlots import create_cleavage_site_plot
from Settings import Settings
from Tools import check_multiple_lists_are_identical, \
    only_one_unique_element_in_list


class AnalyzeCleavageSites:
    def __init__(self, fasta_file, cleavage_residues=None):
        self.ReadFastaFile = ReadFastaFile.ReadFastaFile()
        self.fasta_dict = self.ReadFastaFile.read_fasta_file(fasta_file)
        if cleavage_residues is None:
            cleavage_residues = Settings.enzymes[Settings.default_enzyme]
        # amino acids C-terminal of which the enzyme cleaves (X|X')
        self.cleavage_residues = list(cleavage_residues)



    def find_subsequence_in_full_sequence(self, subsequence: str,
                                          full_sequence: str) -> [int, int]:
        """
        Returns position of subsequence which is within annotated sequence

        Parameters
        ----------
        subsequence : str
            Subsequence proteoform sequence.
        full_sequence : str
            Annotated proteoform sequence.

        Returns
        -------
        [int, int]
            Start and endposition (first amini acid: 0) of subsequence
            proteoform in relation to annotated proteoform.

        """
        start_pos = full_sequence.find(subsequence)
        end_pos = start_pos + len(subsequence)
        return start_pos, end_pos



    def check_nterminal_truncation(self, start_pos):
        """ True if N-terminal truncated (start methionine excision does
        not count as truncation) """
        return start_pos != 0 and start_pos != 1



    def check_cterminal_truncation(self, full_sequence, end_pos):
        """ True if C-terminal truncated """
        return end_pos != len(full_sequence)


    def check_truncations(self, truncations, full_sequence, start_pos, end_pos):
        # truncations = [N- and C-term, N-term, C-term, Full length]
        n_term_truncation = self.check_nterminal_truncation(start_pos)
        c_term_truncation = self.check_cterminal_truncation(full_sequence, end_pos)
        if n_term_truncation and c_term_truncation:
            truncations[0] += 1
        elif n_term_truncation and not c_term_truncation:
            truncations[1] += 1
        elif c_term_truncation and not n_term_truncation:
            truncations[2] += 1
        elif not c_term_truncation and not n_term_truncation:
            truncations[3] += 1
        return truncations


    def check_specificity(self, full_sequence, start_pos, end_pos,
                          specificity=None):
        if specificity is None:
            specificity = self.cleavage_residues
        if not self.check_cterminal_truncation(full_sequence, end_pos):
            c_term_specific = True
        elif full_sequence[end_pos - 1] in specificity:
            c_term_specific = True
        else:
            c_term_specific = False
        if not self.check_nterminal_truncation(start_pos):
            n_term_specific = True
        elif full_sequence[start_pos - 1] in specificity:
            n_term_specific = True
        else:
            n_term_specific = False

        return n_term_specific, c_term_specific




    def _anylaze_methionine_cleavage(self, start_pos, full_sequence):
        """ Returns [cleaved, not_cleaved]: the residue following the start
        methionine in the matching slot, False otherwise """
        cleaved = False
        not_cleaved = False
        if full_sequence[0] != "M" or len(full_sequence) < 2:
            pass
        elif start_pos == 0:
            not_cleaved = full_sequence[1]
        elif start_pos == 1:
            cleaved = full_sequence[1]
        return [cleaved, not_cleaved]


    def _show_progress(self, i, total, progress_callback=None):
        if i%500 == 0:
            print ("{} (= {:.0%}) proteoforms processed".format(i, i/total))
            if progress_callback is not None:
                progress_callback(i, total)


    def determine_specificity(self, specificity):
        spec = ""
        n_term, c_term = specificity
        if n_term and c_term: spec = "Full-specific"
        elif n_term and not c_term: spec = "Semi-specific" #"Semi Specific N-term"
        elif not n_term and c_term: spec = "Semi-specific" #"Semi Specific C-term"
        elif not n_term and not c_term: spec = "Un-specific"
        return spec


    def _count_missed_cleavages(self, sequence, specificity=None):
        """ counts cleavage residues within the peptide, the C-terminal
        residue is not counted """
        if specificity is None:
            specificity = self.cleavage_residues
        c = Counter(sequence[:-1])
        count = 0
        for aa in specificity:
            count += c[aa]
        return count


    def analyze_missed_cleavages(self, sequences, specificity=None):
        missed_cleavages_list = []
        for sequence in sequences:
            count_missed_cleavage = self._count_missed_cleavages(sequence, specificity)
            missed_cleavages_list.append(count_missed_cleavage)
        return missed_cleavages_list


    @staticmethod
    def _sequence_window(full_sequence, center, flank=Settings.icelogo_flank):
        """ Returns full_sequence[center - flank : center + flank]; positions
        outside the protein are filled with Settings.icelogo_padding so that
        all windows have the same length """
        pad = Settings.icelogo_padding * flank
        padded = pad + full_sequence + pad
        return padded[center:center + 2 * flank]


    def find_subsequence_termini(self, sequences, prsms, progress_callback=None):
        """ all proteoforms, that were not identified in annotated proteoform
            search, level = proteoform or prsms ->
            # Proteoform-Level: Count #Proteoforms, PrSMs-Level: Count #PrSMs

            progress_callback(i, total) is called every 500 sequences """
        sequences = list(sequences)
        prsms = list(prsms)
        number_sequences = len(sequences)
        # rows: X', columns: X (transposed before returning)
        aa_df = pd.DataFrame(0, columns = Settings.aa_list, index = Settings.aa_list)
        ambigious = 0
        not_found = []
        number_considered_subsequence_proteoforms = 0
        # truncations = [N- and C-term, N-term, C-term, Full length]
        truncations = [0, 0, 0, 0]
        # protease specificity
        protease_specificity = {"Full-specific": 0, "Semi-specific": 0,
                                "Un-specific": 0}
        # {Accession: [Full_Sequence, [StartPos1, Endpos1, sequence, #prms], ...]}
        accession_proteoforms = {}
        # Methionin cleavaed [[cleaved], [not-cleaved]]
        met_cleav = {Settings.not_cleaved: [], Settings.cleaved: []}
        ### for icelogos
        nterm_icelogo, cterm_icelogo  = [], []
        for index, (sequence, prsm) in enumerate(zip(sequences, prsms)):
            self._show_progress(index, number_sequences, progress_callback)
            prots = self.ReadFastaFile.find_sequence(self.fasta_dict,
                                                     sequence)
            counter_ = 1
            if len(prots) > 1:
                ambigious += 1
            elif len(prots) == 0:
                not_found.append(sequence)
                continue
            # if multiple proteins, check if all have the same potential cleavage site
            nterm_sites, cterm_sites = [], []
            nterm_windows, cterm_windows = [], []
            specificity_terms = []
            # if multiple proteins, check if all have the same truncation
            truncations_temp = []
            met_temp = []
            # check for each protein from which the sequence proteoform
            # can arise the X|X' position
            for accession in prots:
                full_sequence = self.ReadFastaFile.find_protein(self.fasta_dict,
                                                                    accession)
                start_pos, end_pos = self.find_subsequence_in_full_sequence\
                                                    (sequence, full_sequence)
                if accession not in accession_proteoforms:
                    accession_proteoforms[accession] = [full_sequence, []]
                accession_proteoforms[accession][1].append([start_pos, end_pos,
                                                            sequence, prsm])
                truncations_temp.append(self.check_truncations([0,0,0,0],
                                        full_sequence, start_pos, end_pos))
                #C-terminal truncation?
                if self.check_cterminal_truncation(full_sequence, end_pos):
                    cterm_sites.append((full_sequence[end_pos - 1],
                                        full_sequence[end_pos]))
                    cterm_windows.append(self._sequence_window(full_sequence,
                                                               end_pos))
                # N-terminal truncation?
                if self.check_nterminal_truncation(start_pos):
                    nterm_sites.append((full_sequence[start_pos - 1],
                                        full_sequence[start_pos]))
                    nterm_windows.append(self._sequence_window(full_sequence,
                                                               start_pos))
                # Specificity
                specificity_terms.append(
                    self.check_specificity(full_sequence, start_pos, end_pos))
                met_temp.append(tuple(self._anylaze_methionine_cleavage(
                                                start_pos, full_sequence)))
            # consider X|X' only if all possible proteins give the same X|X'
            cterm_unique = len(cterm_sites) == len(prots) and \
                only_one_unique_element_in_list(cterm_sites)
            nterm_unique = len(nterm_sites) == len(prots) and \
                only_one_unique_element_in_list(nterm_sites)
            if cterm_unique:
                x, x_prime = cterm_sites[0]
                aa_df.loc[x_prime, x] += counter_
                cterm_icelogo.append(cterm_windows[0])
            if nterm_unique:
                x, x_prime = nterm_sites[0]
                aa_df.loc[x_prime, x] += counter_
                nterm_icelogo.append(nterm_windows[0])
            if nterm_unique or cterm_unique:
                number_considered_subsequence_proteoforms += 1

            if only_one_unique_element_in_list(specificity_terms):
                specificity = self.determine_specificity(specificity_terms[0])
                protease_specificity[specificity] += 1
            # consider truncation only if for all possible proteins the same
            if check_multiple_lists_are_identical(truncations_temp):
                truncations = [i + j for i, j in zip(truncations, truncations_temp[0])]
                # Methionine-cleavage: only if residue after Met is unique
                if only_one_unique_element_in_list(met_temp):
                    cleaved, not_cleaved = met_temp[0]
                    if cleaved: met_cleav[Settings.cleaved].append(cleaved)
                    if not_cleaved: met_cleav[Settings.not_cleaved].append(not_cleaved)
        if progress_callback is not None:
            progress_callback(number_sequences, number_sequences)
        aa_df = aa_df.T
        aa_df = aa_df.sort_index(ascending=False)

        if not_found:
            print("{} sequences not found in fasta file, e.g. {}".format(
                len(not_found), not_found[:5]))
        print("Ambiguous sequences (can arise from multiple proteins):", ambigious)
        print("Considered Proteoforms", number_considered_subsequence_proteoforms)
        print("Total potential cleavage events: {}".format(aa_df.sum().sum()))

        # N- and C-terminal windows are independent sets of sequences and
        # have different lengths -> columns are padded with NaN
        data_icelogo_df = pd.DataFrame({"N-term": pd.Series(nterm_icelogo, dtype=object),
                                        "C-term": pd.Series(cterm_icelogo, dtype=object)})

        return(aa_df, accession_proteoforms, truncations, met_cleav,
               protease_specificity, data_icelogo_df)



    def binaric_visualization(self, coverage, sequence_length, vis_length = 100):
        """ Text visualization of the sequence coverage: the protein is
        scaled to vis_length characters, covered parts are shown as '.' """
        rel_length = vis_length / sequence_length
        visualization_binaric = [0] * vis_length
        for position in coverage:
            j = min(int(position * rel_length), vis_length - 1)
            visualization_binaric[j] = 1
        visualization = "".join("." if i else " " for i in visualization_binaric)
        return visualization



    def coverage_dataframe(self, accession_proteoforms):
        """ Table with the sequence coverage of all identified proteins """
        protein_groups_properties = self.analyze_sequence_coverage(accession_proteoforms)
        df = pd.DataFrame.from_dict(protein_groups_properties, orient ="index")
        df.columns = ["Protein Accession", "Sequence Coverage / %", "#Peptides",
                      "Sequence Length",
                      "#Cleavage Residues ({})".format(", ".join(self.cleavage_residues)),
                      "Visualization"]
        df["Sequence Coverage / %"] = (df["Sequence Coverage / %"] * 100).round(1)
        return df.sort_values(by="#Peptides", ascending=False, kind="stable")



    def analyze_sequence_coverage(self, accession_proteoforms):
        protein_groups_properties = {}
        for accession in accession_proteoforms:
            full_sequence = accession_proteoforms[accession][0]
            cov = set()
            starts, ends, sequences, psms = list(zip(*accession_proteoforms[accession][1]))
            for s, e in zip(starts, ends):
                cov.update(range(s, e))
            coverage = sorted(cov)
            seq_cov = len(coverage)/len(full_sequence)

            vis = self.binaric_visualization(coverage, len(full_sequence))
            counts = Counter(full_sequence)
            protein_groups_properties[accession] = [accession, seq_cov, len(sequences),
                                       len(full_sequence),
                                       sum(counts[aa] for aa in self.cleavage_residues),
                                       vis]

        return protein_groups_properties




    def analyze_aa_content_in_database(self, plot=True):
        """ Counts all X|X' pairs within the fasta database """
        sequences  = list(self.fasta_dict.values())
        aa_dict = {}
        for aa in Settings.aa_list:
            aa_dict[aa] = {}
            for aa2 in list(reversed(Settings.aa_list)):
                aa_dict[aa][aa2] = 0
        for sequence in sequences:
            for aa_1, aa_2 in zip(sequence, sequence[1:]):
                aa_dict[aa_2][aa_1] += 1
        df = pd.DataFrame(aa_dict)
        print(df)
        if plot:
            create_cleavage_site_plot(df)
        return df
