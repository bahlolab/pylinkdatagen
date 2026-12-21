# linkdatagen annot fetch

This command downloads one of the annotations of a release and checks it. Use it if you do not want to build an annotation. The last line on standard output is the path of the file, so you can use the command inside `--annot`:

```sh
linkdatagen run --annot "$(linkdatagen annot fetch grch38_1kg30x_decode2019)" ...
```

[Fetching a release annotation](../../annotations.md#fetching-a-release-annotation) lists the names and describes the cache.

::: linkdatagen annot fetch
