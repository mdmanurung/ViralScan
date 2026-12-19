"""The passive context handed to each Snakemake worker script's ``run(ctx)``.

A Run Context bundles the two Run-level facts every worker needs — the config
and the kb-python output layout — into one value that is *passed in* rather than
read from Snakemake's magic globals. Moving the seam from the global to a
function parameter is what lets the worker logic be imported and tested directly
(no ``runpy`` / fake-``snakemake`` dance, no mirror re-implementations).

It is deliberately passive: it answers "what / where", it performs no I/O. See
``CONTEXT.md`` ("Run Context").
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from pathlib import Path
from typing import Union

from viralscan._internal.kb_outputs import KbCountOutputs
from viralscan._internal.runconfig import RunConfig


@dataclass(frozen=True)
class RunContext:
    config: RunConfig
    outputs: KbCountOutputs

    @classmethod
    def from_config(cls, config: RunConfig) -> RunContext:
        """Build from a :class:`~viralscan._internal.runconfig.RunConfig` (the testable seam)."""
        return cls(config, KbCountOutputs.from_config_output(config.output))

    def with_cores(self, cores: int) -> RunContext:
        """Same Run with the CPU budget replaced (the rule's scheduler-reserved threads)."""
        return RunContext(replace(self.config, cores=int(cores)), self.outputs)

    @classmethod
    def from_yaml(cls, path: Union[str, Path]) -> RunContext:
        """Build from a ``config.yaml`` on disk (the production seam)."""
        return cls.from_config(RunConfig.load(path))
