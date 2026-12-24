# Guest guide — the project in plain words

**English** · [Português](../pt-BR/convidados.md) · [Español](../es/invitados.md) · [← back to README](../../README.md) · other guides: [scientists](scientists.md), [developers](developers.md)

No science background needed. Five minutes.

## What disease is this about?

Creutzfeldt–Jakob disease is a rare brain disease. About one or two people in a million get it each year. It is caused by a protein in the brain, called the prion protein, that folds into the wrong shape and makes other copies fold wrongly too. It gets worse quickly and, today, there is no cure. Most cases appear with no known cause; doctors call these "sporadic".

## What did other scientists already find?

In 2020 a large international team compared the DNA of about 4,000 people who had the disease with about 13,500 people who did not. They found three places in our DNA where small differences are linked to a higher or lower risk. One of them is near a gene called **STX6**. They shared their summary results publicly, so anyone can check them.

## What did this project do?

It checked their work, independently and from scratch:

- It downloaded the public data and confirmed it was complete and undamaged.
- It rewrote the calculations itself, instead of trusting ready-made tools, and then compared its answers with the standard tools to make sure they agree.
- It found the same three DNA places, with the same strength, without being told where to look.
- It asked a follow-up question: is the risk signal near STX6 the same one that changes how much STX6 is "switched on" in the brain? Using about 2,009 brain samples (some people gave more than one), the answer is very probably yes (a score of 0.98 out of 1).
- It also looked at two smaller public studies, one of brain tissue and one of blood.

## Is this a new discovery?

No, and the project says so clearly. Other teams had already reached the STX6 conclusion. The value here is different: showing that an outsider can verify important public results, step by step, and get the same answers.

## The mistake, and why it is kept on record

An earlier version of this project said the opposite about STX6. That was wrong. The cause was a small error in a formula, like multiplying by the wrong number in a long calculation. When it was found, it was fixed, checked again against the standard tool, and written down openly in a corrections file ([`CORRECOES.md`](../../CORRECOES.md)). Hiding a mistake would make every other number less trustworthy; showing it makes them more trustworthy.

## What this does **not** mean

- It does not mean STX6 *causes* the disease. It means the same DNA difference is linked to both the disease risk and to STX6 activity. That is a clue, not proof.
- It is not medical advice and it says nothing about any one person's risk.
- It has not yet been reviewed by other experts (peer review).

## Why should anyone trust it?

Automated checks protect the project's key numerical claims. The calculation scripts are rerun or compared with generated reports, and the GTEx correlation values shown in the scientific guide are checked against the sensitivity analysis. If a checked result or evidence record diverges, CI fails. This does not mean every sentence has its own numerical assertion; it means the core results explicitly covered by the tests have automated safeguards.

## Words you might see

| Word | Meaning |
|---|---|
| DNA | The instruction book inside every cell |
| Gene | One "chapter" of that book, with instructions for one product |
| GWAS | A study that compares the DNA of people with and without a disease |
| Expression | How strongly a gene is switched on |
| Colocalization | A test of whether two signals come from the same DNA difference |
| Peer review | Checking by independent experts before formal publication |

Want more detail? Read the [scientific guide](scientists.md). Curious about the code? Read the [developer guide](developers.md).
