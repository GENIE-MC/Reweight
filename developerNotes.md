```
cd $GENIE_REWEIGHT
cmake -S . -B build -DCMAKE_EXPORT_COMPILE_COMMANDS=ON
cppcheck \
        --enable=style \
        --check-level=exhaustive \
        --std=c++20 \
        --project=build/compile_commands.json \
        --max-ctu-depth=8
```


```
find ./src/ -depth -type f \( -name "*.cxx" -o -name "*.hxx" \) -exec clang-format -i {} +
```