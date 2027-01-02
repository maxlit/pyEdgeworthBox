# Use a specific base image version from quay.io
FROM quay.io/jupyter/minimal-notebook:x86_64-python-3.12.11

# The base image runs as the unprivileged ${NB_USER}; create /app as root and hand it over,
# so that the install below and notebooks saved from Jupyter can write there
USER root
RUN mkdir /app && chown ${NB_UID}:${NB_GID} /app
USER ${NB_UID}

# Set the working directory in the container to /app
WORKDIR /app

# Copy the pyproject.toml and uv.lock files into the container at /app
COPY --chown=${NB_UID}:${NB_GID} pyproject.toml uv.lock /app/

# Install uv and the locked dependencies into the image's conda environment (the one the
# Jupyter kernel uses) instead of a separate .venv; --inexact keeps Jupyter's own packages
RUN pip install --progress-bar off uv && \
    UV_PROJECT_ENVIRONMENT=/opt/conda uv sync --locked --no-dev --no-install-project --inexact

# Copy the contents of the pyEdgeworthBox repository into the container
COPY --chown=${NB_UID}:${NB_GID} . /app/

#RUN pip install --progress-bar off twine && python setup.py sdist bdist_wheel


# Continue with any other commands you need
CMD ["jupyter", "notebook", "--ip=0.0.0.0", "--port=8888", "--no-browser", "--allow-root", "--NotebookApp.token="]
