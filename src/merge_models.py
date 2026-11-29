import logging
import pickle
from pathlib import Path
from typing import Any, List, Optional

from interpret.glassbox import merge_ebms as interpret_merge_ebms
from classify_with_scaling import (
    get_zero_score_names,
    remove_zero_score_terms_by_name,
)
from helper_funcs import align_model_features

logger = logging.getLogger(__name__)


def merge_ebms(
    input_models: List[str],
    output_path: Optional[str] = None,
) -> None:
    """Merge models and optionally save the result without benchmark evaluation."""
    if not input_models:
        raise ValueError("At least one model path must be provided.")

    fifa_install_dir = Path(__file__).resolve().parents[1]
    bundled_models = {
        "NYGC1": "ebm_hyperparams_NYGC1.pkl",
        "NYGC2": "ebm_hyperparams_NYGC2.pkl",
        "BLGSP": "ebm_hyperparams_CGCI-BLGSP.pkl",
        "CGCI-BLGSP": "ebm_hyperparams_CGCI-BLGSP.pkl",
        "HTMCP": "ebm_hyperparams_CGCI-HTMCP.pkl",
        "CGCI-HTMCP": "ebm_hyperparams_CGCI-HTMCP.pkl",
    }
    models: List[Any] = []
    for model_path in input_models:
        filename = bundled_models.get(model_path)
        path = fifa_install_dir / "models" / filename if filename else Path(model_path)
        if not path.is_file():
            raise FileNotFoundError(f"Model file {path} does not exist.")
        with path.open("rb") as model_file:
            models.append(pickle.load(model_file))

    reference_feature_names = list(models[0].feature_names_in_)
    for model_path, model in zip(input_models, models):
        align_model_features(model, reference_feature_names, model_label=model_path)

    if len(models) > 1:
        zero_score_names = get_zero_score_names(models)
        models = [
            remove_zero_score_terms_by_name(model, zero_score_names)
            for model in models
        ]
        ebm = interpret_merge_ebms(models)
    else:
        ebm = models[0]

    if output_path:
        with Path(output_path).open("wb") as file:
            pickle.dump(ebm, file)
        logger.info("Merged model saved to: %s", output_path)
