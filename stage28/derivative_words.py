#!/usr/bin/env python3
"""Reproduce complete original-field tensor examples for ordered words.

These finite fixtures check the executable all-word moment rule.  The
all-word statement itself follows from the finite numerator-degree bound
and the exact parameter formula, not from extrapolating these examples.
"""
import json
from pathlib import Path

import derivative_q1 as D

CHANNELS=("f_f_LV_g2","f_lb0_LL_g2","f_lb1_LL_g2")
WORDS=(((),()),((0,),()),((1,),()),((0,1),()),((1,0),()),((0,),(1,)))


def main():
    for name in CHANNELS:
        data=D.load_raw(name)
        output={}
        for words in WORDS:
            tensor=D.evaluate_words(data,*words)
            output[str(words)]=[
                {"colour":colour,"external_indices":indices,"coefficient":str(coefficient)}
                for (colour,indices),coefficient in sorted(tensor.items(),key=lambda item:repr(item[0]))]
        result={"raw_file":"derivative_raw_"+name+".json","output":output}
        file=Path(__file__).with_name("derivative_words_"+name+".json")
        file.write_text(json.dumps(result,indent=2)+"\n")
        print(json.dumps({"channel":name,"ordered_word_fixtures":len(WORDS),
                          "entries_per_word":[len(row) for row in output.values()]}),flush=True)


if __name__=="__main__":main()
