### What is fastNf? What is Nf?

This is the source code for "fastNf", a C++ program to calculate Nf for a
given MSA. "fastNf" re-implements "calNf" C++ style vector operations into
C style array operation, resulting in approximately 3 times faster speed.
The result is slightly different from "calNf", but should not be a problem
in most settings.

Nf is a metric to quantify sequence diversity in MSA, defined as:

```
       1      Nseq              1
Nf= ------  * sum  ( --------------------------- )               ...... (1)
    sqrt(L)   i=1         Nseq
                     1 +  sum   I[ Sij >= Scut ]
                        j=1,j!=i
```

Here, L is the length of query, Nseq is the number of sequences in MSA, Scut
is the sequence identity cutoff above which two sequences are considered to
be belong to the same sequence cluster, Sij is the sequence identity between
sequence i and sequence j.

I[ ] is Iverson bracket, which equals to 1 if the condition in the bracket
(Sij > Scut) is true, and equals to 0 otherwise.

### How to use fastNf?

You can compile the fastNf program by:

```bash
$ cd src
$ make fastNf
```

The simplest way to run fastNf is just provide the PSICOV format alignment
seq.aln and the sequence identity cutoff Scut=0.8

```bash
$ fastNf seq.aln 0.8
```

In the above example, setting the last argument to 0.8 or to 80 will give
the same result, as in the second case, calNf assumes 80 is percentage
sequence identity because it is larger than 1. Also note that the above
example calculate the exact Nf, which is time consuming to obtain, calNf
has many option to obtain approximate Nf. A comprehesive document on this
option can be obtain by running calNf without argument.

### Is Nf a reasonable measurement of sequence diversity?

In this section, we check a simple example to see whether Nf make sense.
Let us use the notation "Neff" to represent the summation in equation (1),
which can therefore be re-written as

```
       1
Nf= ------   * Neff                                            ....... (2)
    sqrt(L)
```

Here, Neff is a measurement of the number of non-redundant sequences in MSA.
Let us consider the following example:

In the MSA with Nseq=N sequences, the first half of the sequences are 
non-redundant, while the second half of the sequences are redundant.
Mathematically, this can be expressed as:

```
Sij <= Scut   if 1 <= i <= N/2 and j!=i;
Sij >  Scut   if N/2+1 <= i, j <= N;
```

In this case, the exact number of effective sequences should be ( N/2 + 1 ),
where N/2 is the number of effective sequence in the first half of the MSA,
while 1 is the number of effective sequence in the second half. The 
following proof shows that in this example, Neff in equation (2) is exactly
(N/2 + 1).

```
        N              1
Neff = sum ( --------------------------- )
       i=1         N
             1 +  sum   I[ Sij >= Scut ]
                j=1,j!=i
     

       N/2              1
     = sum ( --------------------------- )
       i=1         N
             1 +  sum   I[ Sij >= Scut ]
                j=1,j!=i

             N              1
        +   sum  ( --------------------------- )
          i=N/2+1        N
                    1 + sum   I[ Sij >= Scut ]
                      j=1,j!=i


       N/2     1
     = sum ( ------ )
       i=1   1 +  0

             N              1
        +   sum  ( ------------------------------------------------------ )
          i=N/2+1       N/2                        N
                   1 +  sum I[ Sij >= Scut ] +    sum      I[ Sij >= Scut ]
                        j=1                   j=N/2+1,j!=i


                N              1
     =  N/2 +  sum  ( -------------------------- )               ...... (3)
             i=N/2+1       N/2       N
                      1 +  sum 0 +  sum       1
                            j=1    j=N/2+1,j!=i


                N              1
     =  N/2 +  sum  ( ------------------ )                       ....... (4)  
             i=N/2+1  1 +  0 +  (N/2 -1)
```

        Here, note that from (3) to (4), the last summation equals to
        (N/2 -1), not N/2. This is because we only consider j!=i in the
        last summation. Continuing on equation (4):

```
                 N    
Neff  =  N/2 +  sum   2/N
               i=N/2+1  

      =  N/2 + N/2 * 2/N

      =  N/2 + 1
```
-------------------------
Chengxin Zhang 2019-09-30
