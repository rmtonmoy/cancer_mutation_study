
import requests
import json

schema_path = '/scratch/rm54254/BioInfo/phosformer/cancer_mutation_study/data/README_CancerMutationCensus_AllData_v101_GRCh37.txt'

def chat_with_model(prompt, model_size="70b"):
    """
    Send a chat request to the model service.
    Args:
    prompt (str): Your input text
    model_size (str): Either "32b" or "70b"
    """
    BASE_URL = "http://172.22.149.139:8000"

    endpoint = f"{BASE_URL}/v1/chat/{model_size}"
    payload = {
        "messages": [
            {
            "role": "user",
            "content": prompt
            }
        ],
        "stream": False
    }
    response = requests.post(endpoint, json=payload)
    return response.json()



def get_filter(extra_prompt):

    with open(schema_path, "r") as f:
        schema = f.read()
        prompt = f"I have a dataset that contains cancer mutation information. It .has the following column names and data content: {schema}. I have loaded the whole document as a pandas dataframe. I want to apply interesting filters on the whole dataset to study effects of mutation on protein kinase substrate specificity. Suggest me some interesting  filters as code so that I can use that to filter dataframe data. Also write an explanation why you choose this filter.Give your top 5."
        prompt = prompt + extra_prompt

        response = chat_with_model(prompt, "70b")
        return response['message']['content']


if __name__ == "__main__":
    print(get_filter(""))