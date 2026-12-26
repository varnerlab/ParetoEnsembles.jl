# Releasing ParetoEnsembles 0.1.2

[General](https://github.com/JuliaRegistries/General/blob/master/P/ParetoEnsembles/Versions.toml) records the source tree for each version. The [0.1.1 registration](https://github.com/JuliaRegistries/General/pull/151187) used JuliaHub Registrator on `master`. A GitHub release is a separate step.

## Verify the candidate

After the fix branch passes CI and is merged, use a clean checkout of the merged commit. Check that `Project.toml` contains version `0.1.2` and UUID `5a671d39-efd4-4f73-b77d-a08726cdc8b7`. Record the commit and tree IDs and run the package tests.

```sh
git status --short
git rev-parse HEAD
git rev-parse 'HEAD^{tree}'
julia --project=. --startup-file=no --threads=4 -e 'using Pkg; Pkg.test()'
```

## Register with General

Use the [Registrator web interface](https://github.com/JuliaRegistries/Registrator.jl#via-the-web-interface) on JuliaHub with repository `https://github.com/varnerlab/ParetoEnsembles.jl` and branch `master`. Confirm that the branch tip still matches the tested commit before submitting. Check the generated General pull request for the correct UUID, version, commit and tree. Resolve any registry checks in that pull request and wait for it to merge.

## Verify the registry installation

Once General lists 0.1.2, run the following in a fresh Julia process. Compare the printed tree hash with the recorded Git tree. If the version is unavailable, check registry propagation before retrying the installation.

```julia
using Pkg  # Install the registered version in an isolated environment.

# Resolve only the exact release from the updated registry.
Pkg.activate(; temp=true)
Pkg.Registry.update()
Pkg.add(name="ParetoEnsembles", version="0.1.2")

# Verify the installed package identity and test its published source.
uuid = Base.UUID("5a671d39-efd4-4f73-b77d-a08726cdc8b7")
info = Pkg.dependencies()[uuid]
@assert info.version == v"0.1.2"
println(info.tree_hash)
Pkg.test("ParetoEnsembles")
```

## Publish the matching GitHub release

Check for an existing `v0.1.2` tag or release first. If absent, create the tag on the recorded commit and use the [release notes](CHANGELOG.md) for the GitHub release. If the tag exists, verify its target before publishing. Never move an existing public version tag to a different commit.
