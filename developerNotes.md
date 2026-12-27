```
cmake -S $GENIE_REWEIGHT -B . -DCMAKE_EXPORT_COMPILE_COMMANDS=ON
jq '[.[] | select(.file | (endswith("Dict.cxx") | not))]' \
    compile_commands.json > compile_commands_cppcheck.json \
&& cppcheck \
    --enable=unusedFunction \
    --check-level=exhaustive \
    --std=c++20 \
    --project=compile_commands_cppcheck.json \
    --max-ctu-depth=8
```


```
find ./src/ -depth -type f \( -name "*.cxx" -o -name "*.hxx" \) -exec clang-format -i {} +
```