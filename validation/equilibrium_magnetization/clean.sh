#!/usr/bin/env bash
# Removes the simulations (cases/). The folder results/ and the figures stay.
cd "$(dirname "${BASH_SOURCE[0]}")" && rm -rf cases
