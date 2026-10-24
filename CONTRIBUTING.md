# Contributing to agrometeorologiapy

*[🇧🇷 Português abaixo](#contribuindo-com-o-agrometeorologiapy)*

Thank you for your interest in improving `agrometeorologiapy`! Contributions of
any size are welcome: bug reports, corrections to formulas or documentation,
new methods, examples and translations.

## Reporting a bug or a wrong result

Open an [issue](https://github.com/fcoliveira-utfpr/agrometeorologiapy/issues/new/choose)
with:

- the package version (`agrometeorologiapy.__version__`) and Python version;
- a minimal example that reproduces the problem;
- the value you expected and, for formulas, the **source** (book, paper,
  equation number) the expected value comes from.

Agrometeorological formulas often appear in slightly different forms in the
literature, so the source is what lets us decide which form is right.

## Suggesting a new method

Open an issue describing the method, its reference (with DOI when
available) and a worked example from the literature that can be used as a
test. Methods are only added together with a test against a published value.

## Contributing code

1. Fork the repository and create a branch from `main`.
2. Install in development mode and run the tests:

   ```bash
   pip install -e ".[dev]"
   pytest
   ```

3. Follow the structure of the package:
   - **Implement in English** in `src/agrometeorologiapy/en/` (the core), with
     FAO-56 terminology and symbols where they exist, and a NumPy-style
     docstring (parameters, units, returns, reference).
   - **Expose the Portuguese name** in the corresponding Portuguese module
     (`radiacao.py`, `umidade.py`...) with `_traduzir`, mapping the
     parameters, and a Portuguese docstring. See
     [`docs/API_PT_EN.md`](docs/API_PT_EN.md) for the naming conventions.
   - Add the function to `en/__init__.py`, `__init__.py` and the name table
     in `docs/API_PT_EN.md`.
4. Add tests in `tests/`, preferably reproducing a worked example from the
   source, and document the formula in `docs/FORMULAS.en.md` and
   `docs/FORMULAS.md`.
5. Add an entry to `CHANGELOG.md` under "Não lançado" (Unreleased).
6. Open a pull request describing the change and its reference.

`tests/test_i18n.py` checks automatically that every Portuguese function has
an English counterpart with a matching signature.

## Code of conduct

This project follows the [Code of Conduct](CODE_OF_CONDUCT.md). By
participating, you agree to abide by it.

---

# Contribuindo com o agrometeorologiapy

Obrigado pelo interesse em melhorar o `agrometeorologiapy`! Toda contribuição
é bem-vinda: relatos de erro, correções de fórmulas ou da documentação, novos
métodos, exemplos e traduções.

- **Erro ou resultado incorreto:** abra uma
  [issue](https://github.com/fcoliveira-utfpr/agrometeorologiapy/issues/new/choose)
  com a versão do pacote, um exemplo mínimo, o valor esperado e a **fonte**
  (livro, artigo, número da equação) desse valor.
- **Novo método:** abra uma issue com a referência (com DOI, se houver) e um
  exemplo resolvido da literatura, que servirá de teste.
- **Código:** a implementação fica em inglês, em `src/agrometeorologiapy/en/`;
  o nome em português é exposto no módulo correspondente (`radiacao.py`,
  `umidade.py`...) com `_traduzir` e docstring em português. Inclua testes,
  a documentação da fórmula em `docs/FORMULAS.md` e `docs/FORMULAS.en.md` e
  uma entrada no `CHANGELOG.md`. Os passos detalhados estão na seção em
  inglês acima.

Este projeto segue o [Código de Conduta](CODE_OF_CONDUCT.md).
