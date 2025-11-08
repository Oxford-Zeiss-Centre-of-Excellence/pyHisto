# Use official pixi image as base
FROM ghcr.io/prefix-dev/pixi:latest AS builder

# Set working directory
WORKDIR /app

# Copy pixi configuration files
COPY pixi.toml pyproject.toml setup.py requirements.txt ./

# Copy source code
COPY pyHisto ./pyHisto

# Install dependencies using pixi
RUN pixi install

# Install the package in editable mode
RUN pixi run install

# Runtime stage
FROM ghcr.io/prefix-dev/pixi:latest

WORKDIR /app

# Copy the pixi environment and installed package from builder
COPY --from=builder /app/.pixi /app/.pixi
COPY --from=builder /app/pixi.toml /app/pyproject.toml /app/setup.py /app/requirements.txt ./
COPY --from=builder /app/pyHisto ./pyHisto

# Copy tests directory
COPY tests ./tests

# Set environment to use pixi
ENV PATH="/app/.pixi/envs/default/bin:$PATH"

# Expose Jupyter port
EXPOSE 8888

# Default command runs bash (can override to run jupyter)
CMD ["/bin/bash"]
