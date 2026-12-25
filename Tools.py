# -*- coding: utf-8 -*-
"""
Created on Wed Oct  5 13:29:53 2022

@author: Philipp
"""







def only_one_unique_element_in_list(l):
    number_unique_elements = len(list(set(l)))
    return True if number_unique_elements == 1 else False 
    
    
    
def check_multiple_lists_are_identical(ll):
    if len(ll) == 0: return True
    h1 = []
    l1 = ll[0]
    for l2 in ll[1:]:
        h1.append(l1 == l2)
    return False if False in h1 else True
