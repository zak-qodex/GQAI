#!/usr/bin/env bash
cd "/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle"
q() { bash harness/run.sh harness/certify.py dqi work/dqi-source/out/$1.kmb --agent dqi-source --quick --note "$2" | tr -d '\n '; echo; }
q guard892 "ahoirg/SomeJoint q18 source, ceiling guard 893->892 (Q stays 893; paired_source flags unguarded)"
q guard891 "ahoirg/SomeJoint q18 source, ceiling guard 893->891 (Q stays 893)"
q guard890 "ahoirg/SomeJoint q18 source, ceiling guard 893->890 (Q stays 893)"
q guard889 "ahoirg/SomeJoint q18 source, ceiling guard 893->889 (Q stays 893)"
q h4 "ahoirg/SomeJoint q18 source, homogeneous chains from group 4 (public 6), explicit poles 4-6, bank 7-16"
q h5 "ahoirg/SomeJoint q18 source, homogeneous chains from group 5 (public 6), explicit poles 5-6, bank 7-16"
