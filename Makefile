.PHONY: release clean run

release:
	@echo "Building release version..."
	cargo build --release --target x86_64-unknown-linux-gnu
	@echo "Moving binary to main directory..."
	mv target/x86_64-unknown-linux-gnu/release/CompareScaffolds .
	@echo "Build complete. Executable 'CompareScaffolds' is in the main directory."

clean:
	@echo "Cleaning up..."
	rm -f CompareScaffolds
	cargo clean
	@echo "Cleanup complete."

run: release
	@echo "Running CompareScaffolds..."
	./CompareScaffolds
	pixi run python plot.py
	@echo "Run complete."
