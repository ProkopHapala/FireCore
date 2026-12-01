Hi Prokop,

sorry, I didn't realize that, without the atom code, the parameter are useless. Attached you have the xyz of all small molecules (also with charges).

About you second email, not sure what you are asking... That some value of R0 makes the interaction vanishing well before the SRcut (= 4 Ang)?

Also, perhaps it is also good to specifiy that in this force field:

- the base potential is Morse (pass --ivdw 4)
- with kMorse = 1.6 (pass  --kmorse 1.6)
- of course Coulomb is there (pass --icoul 1)
- isotropic corrections are H2 (pass --ihbond 2)
- of course dummy atoms are there (pass --epairs 1)
- SR3 interactions (pass --iepairs 3)
- Lepairs is 1.2 Ang (pass --lepairs 1.2)
- SRcut is 4 Ang (pass --srcut 4)

p.