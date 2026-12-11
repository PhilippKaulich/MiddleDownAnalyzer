# -*- coding: utf-8 -*-
"""
Created on Mon Feb  7 10:09:40 2022

@author: Philipp
"""


from bisect import bisect_right

from Bio import SeqIO
from Settings import Settings


class ReadFastaFile:
    def __init__(self):
        # search index: all sequences joined to one string (see find_sequence)
        self._index_source = None
        self._joined = ""
        self._starts = []
        self._accessions = []


    def read_fasta_file(self, fasta_file: str) -> dict:
        """ Returns {accession: sequence}. Entries containing non-standard
        amino acids (e.g. U, X) are skipped. """
        fasta_dict = {}
        skipped = 0
        with open(fasta_file) as handle:
            for fasta in SeqIO.parse(handle, 'fasta'):
                name, sequence = fasta.id, str(fasta.seq)
                if not all(aa in Settings.aa_list for aa in sequence):
                    skipped += 1
                    continue
                try:
                    accession = name.split("|")[1]
                except IndexError:
                    accession = name
                fasta_dict[accession] = sequence
        print("Loaded Fasta file", fasta_file, "({} entries".format(len(fasta_dict)) +
              (", {} entries with non-standard amino acids skipped)".format(skipped)
               if skipped else ")"))
        if not fasta_dict:
            raise ValueError("No protein sequences found in the fasta file.")
        return fasta_dict


    def _build_index(self, fasta_dict: dict):
        self._accessions = list(fasta_dict)
        self._starts = []
        position = 0
        for acc in self._accessions:
            self._starts.append(position)
            position += len(fasta_dict[acc]) + 1
        # "\n" separates proteins, so a match never spans two proteins
        self._joined = "\n".join(fasta_dict[acc] for acc in self._accessions)
        self._index_source = fasta_dict
        self._index_size = len(fasta_dict)


    def find_sequence(self, fasta_dict: dict, seq: str) -> list:
        """ Returns accessions of all proteins containing seq """
        if not seq:
            return []
        if self._index_source is not fasta_dict or \
                self._index_size != len(fasta_dict):
            self._build_index(fasta_dict)
        acc_list = []
        pos = self._joined.find(seq)
        while pos != -1:
            protein_index = bisect_right(self._starts, pos) - 1
            acc_list.append(self._accessions[protein_index])
            # continue search in the next protein
            if protein_index + 1 >= len(self._starts):
                break
            pos = self._joined.find(seq, self._starts[protein_index + 1])
        return acc_list


    def find_protein(self, fasta_dict: dict, accession: str) -> str:
        return fasta_dict[accession]




# NICHT VOLLKOMMEN KORREKT
    def simulate_protease(self, fasta_dict, specifity):
        """ specifity zB DP -> between D and P """
        sequences = fasta_dict.values()
        all_peptides_length = []
        for seq in sequences:
            peptides = seq.split(specifity)
            all_peptides_length.extend([len(i) for i in peptides])

        return all_peptides_length
